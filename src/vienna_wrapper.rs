use crate::types::{DanglesSetting, FoldResult};
use librna_sys::{
    vrna_eval_structure, vrna_fold_compound, vrna_fold_compound_free, vrna_md_set_default,
    vrna_md_t, vrna_mfe, vrna_params_load_defaults, vrna_subopt_cb, VRNA_VERSION_MAJOR,
    VRNA_VERSION_MINOR,
};
use std::error::Error;
use std::ffi::{c_char, c_double, c_float, c_void, CStr, CString};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, MutexGuard};

// ViennaRNA thread-safety and the density_of_states bug
// =====================================================
//
// vrna_mfe and vrna_eval_structure are safe to call concurrently as long as
// each caller builds its own vrna_fold_compound_t; they do not write shared
// global state.
//
// vrna_subopt_cb is not: it writes the public global array
// `density_of_states[MAXDOS + 1]` for every structure it reports. In ViennaRNA
// before 2.8.0 it could also write *before* the start of that array. The bucket
// index is
//
//     e = (int)((structure_energy - min_en) * 10 - correction)
//
// with no lower bound check, so a structure whose energy comes out below
// subopt's internal `min_en` yields a negative index. In 2.6.4 that write
// corrupted the adjacent `last_param_file` pointer and the next
// vrna_fold_compound() call segfaulted inside strncpy.
//
// Fixed upstream in 2.8.0 (commit bc6daf65, 2026-11-06), which clamps the index
// and clears the array per call. See
// https://github.com/ViennaRNA/ViennaRNA/issues/291.
//
// Locking
// -------
// Every entry point here takes one exclusive lock. An earlier version of this
// file claimed vrna_mfe and vrna_eval_structure were safe to call concurrently
// as long as each caller built its own vrna_fold_compound_t. THEY ARE NOT.
// Allowing them to run in parallel (an RwLock taken shared) silently corrupts
// energies: ViennaRNA keeps the scaled energy parameters in global state, so
// concurrent folds read parameters another thread is still rewriting.
//
// Reproducer, with shared access for mfe/eval:
//
//     ostir -j 4 -i tests/input/command_line_FASTA_input.fa
//
// disagrees with the reference by a full 1.0 kcal/mol on Seq1-1@24
// (dG_rRNA:mRNA -14.981 vs -15.981) and Seq1-2@25 (dG_standby -1.0 vs 0.0),
// while -j 1 matches exactly. It is a race, so a passing run proves nothing;
// the T7 and Salis2009 comparisons happened to agree at -j 8.
//
// Consequence: --threads cannot speed up the folding itself. It is kept because
// it is harmless (rayon workers simply queue on this lock) and because the
// reference implementation's own -j parallelises with *processes*, which is the
// only approach that gives each ViennaRNA its own globals.
//
// Repair
// ------
// Reloading the default energy parameters resets `last_param_file` to a valid
// string. Doing that after *every* subopt cost 62% of total runtime (25.0s ->
// 9.6s on the T7 genome), so it now runs only when the precondition for a
// negative index actually held: some returned structure sits strictly below the
// MFE.
//
// That test is a sound superset of the dangerous condition. subopt derives
// `min_en` under dangles=2, and MFE(dangles=2) <= MFE(any other setting), so the
// MFE measured here is always >= `min_en`; anything below `min_en` is therefore
// also below it. Triggering too often is merely slow, never unsafe.
static VIENNA_LOCK: Mutex<()> = Mutex::new(());

/// True when the linked ViennaRNA predates the 2.8.0 density_of_states fix.
///
/// librna-sys regenerates its bindings against the ViennaRNA actually being
/// linked, so this is a compile-time property of this build.
const DOS_BUG_PRESENT: bool =
    VRNA_VERSION_MAJOR < 2 || (VRNA_VERSION_MAJOR == 2 && VRNA_VERSION_MINOR < 8);

/// Counts how often the repair above fired, for `--verbosity 2`.
static DOS_REPAIRS: AtomicUsize = AtomicUsize::new(0);

pub fn dos_repair_count() -> usize {
    DOS_REPAIRS.load(Ordering::Relaxed)
}

pub fn dos_bug_present() -> bool {
    DOS_BUG_PRESENT
}

pub fn vienna_version() -> (u32, u32) {
    (VRNA_VERSION_MAJOR, VRNA_VERSION_MINOR)
}

// The guarded data is ViennaRNA's C global state, not Rust data, so a panic
// elsewhere leaves nothing logically inconsistent here. Without this, one
// panicking fold would fail every later call in the run.
fn vienna_lock() -> MutexGuard<'static, ()> {
    VIENNA_LOCK.lock().unwrap_or_else(|e| e.into_inner())
}

/// RAII wrapper so a fold compound is always freed, including on early return.
struct FoldCompound(*mut librna_sys::vrna_fc_s);

impl FoldCompound {
    /// # Safety
    /// `sequence` must be a valid NUL-terminated sequence string and `md` a
    /// valid model-details struct.
    unsafe fn new(sequence: *const c_char, md: &vrna_md_t) -> Option<Self> {
        let fc = unsafe { vrna_fold_compound(sequence, md, 1) };
        if fc.is_null() {
            None
        } else {
            Some(FoldCompound(fc))
        }
    }

    fn as_ptr(&self) -> *mut librna_sys::vrna_fc_s {
        self.0
    }
}

impl Drop for FoldCompound {
    fn drop(&mut self) {
        unsafe { vrna_fold_compound_free(self.0) };
    }
}

fn make_md(dangles: &DanglesSetting, temp: f32) -> Box<vrna_md_t> {
    unsafe {
        // Heap-allocate so the address is stable after vrna_md_set_default.
        let mut md = Box::new(std::mem::zeroed::<vrna_md_t>());
        vrna_md_set_default(md.as_mut());
        md.temperature = temp as c_double;
        md.noLP = 1;
        // Python's get_paramater_object also sets noPS = 1, but vrna_md_t has no
        // such field in ViennaRNA >= 2.7; it only suppressed PostScript plot
        // files, which this API path never writes.
        if let Ok(t) = dangles.as_int() {
            md.dangles = t;
        }
        md
    }
}

/// Join strands for ViennaRNA: uppercase and T->U, as Python's wrappers do.
fn join_sequences(sequences: &[&str]) -> String {
    sequences.join("&").to_uppercase().replace('T', "U")
}

// MFE ------------

/// Fold and return the *unrounded* energy plus the dot-bracket string.
fn mfe_inner(
    sequences: &[&str],
    temp: f32,
    dangles: &DanglesSetting,
) -> Result<(f32, String), Box<dyn Error>> {
    let joined = join_sequences(sequences);
    let c_sequence = CString::new(joined.clone())?;
    let md = make_md(dangles, temp);
    let mut dot_vec = vec![0u8; joined.len() + 1];

    let _lock = vienna_lock();
    unsafe {
        let fc = FoldCompound::new(c_sequence.as_ptr(), md.as_ref())
            .ok_or("ViennaRNA failed to create a fold compound")?;
        let dot_ptr = dot_vec.as_mut_ptr() as *mut c_char;
        let energy = vrna_mfe(fc.as_ptr(), dot_ptr);
        let dots = CStr::from_ptr(dot_ptr as *const c_char).to_str()?.to_owned();
        Ok((energy, dots))
    }
}

/// Round to 2 decimal places, matching Python's ViennaRNA.mfe().
fn round2(energy: f32) -> f32 {
    (energy as f64 * 100.0).round() as f32 / 100.0
}

pub fn mfe<'a>(
    sequences: &'a Vec<&'a str>,
    _constraints: &'_ str,
    temp: f32,
    dangles: &'_ DanglesSetting,
) -> Result<FoldResult<'a>, Box<dyn Error>> {
    // Guard: ViennaRNA requires at least 2 nucleotides for meaningful folding.
    // For sequences that are too short, return a trivial result (all unpaired, energy 0).
    let total_len: usize = sequences.iter().map(|s| s.len()).sum();
    if total_len < 2 {
        let dots: String = sequences
            .iter()
            .enumerate()
            .map(|(i, s)| {
                if i > 0 { format!("&{}", ".".repeat(s.len())) } else { ".".repeat(s.len()) }
            })
            .collect();
        let (bp_x, bp_y) = dots_to_coordinates(&dots);
        return Ok(FoldResult::create(Some(sequences), 0.0, dots, bp_x, bp_y));
    }

    let (energy, dots) = mfe_inner(sequences, temp, dangles)?;
    let (bp_x, bp_y) = dots_to_coordinates(&dots);
    Ok(FoldResult::create(
        Some(sequences),
        round2(energy),
        dots,
        bp_x,
        bp_y,
    ))
}

// Subopt ----------------

/// Collector handed to the subopt callback through a raw pointer.
struct SuboptSink {
    results: Vec<(String, f32)>,
}

unsafe extern "C" fn subopt_cb_fun(x: *const c_char, y: c_float, z: *mut c_void) {
    // ViennaRNA calls the callback with NULL to signal the end of subopt results
    if x.is_null() || z.is_null() {
        return;
    }

    // A panic unwinding across the C frames here would abort the process, so
    // this callback does nothing fallible: it only copies the string out.
    // Parsing into base pairs happens after vrna_subopt_cb returns.
    let sink: &mut SuboptSink = unsafe { &mut *(z as *mut SuboptSink) };

    let dots = match unsafe { CStr::from_ptr(x) }.to_str() {
        Ok(s) => s.to_string(),
        Err(_) => return,
    };

    sink.results.push((dots, y));
}

/// Python formats each subopt energy as `str(round(energy, 3))` and groups on
/// that string, so reproduce the same key for tie-breaking.
fn energy_key(energy: f32) -> String {
    crate::fmt_f64(((energy as f64) * 1000.0).round() / 1000.0)
}

pub fn subopt<'a>(
    sequences: &'a Vec<&'a str>,
    _constraints: &'_ str,
    energy_gap: f32,
    temp: f32,
    dangles: &'_ DanglesSetting,
) -> Vec<FoldResult<'a>> {
    // Upstream ostir (commit 0a99c04) computes the MFE first and disables the
    // energy-gap threshold when it would overflow ViennaRNA's internal limit,
    // which otherwise prints a warning. Taken before the write lock, since
    // mfe_inner acquires the lock shared.
    let mfe_raw = mfe_inner(sequences, temp, dangles).map(|(e, _)| e).ok();

    // Python compares using its rounded MFE, so match that for the threshold.
    let mfe_energy = mfe_raw.map(|e| round2(e) as f64).unwrap_or(0.0);

    // Python: int((energy_gap + 2.481) * 100) — int() truncates toward zero.
    let mut threshold: i32 = ((energy_gap as f64 + 2.481) * 100.0) as i32;
    if threshold as f64 + mfe_energy * 100.0 > 10_000_000.0 {
        threshold = -1;
    }

    let joined = join_sequences(sequences);
    let c_sequence = match CString::new(joined) {
        Ok(s) => s,
        Err(_) => return vec![],
    };
    let md = make_md(dangles, temp);

    let mut sink = SuboptSink { results: vec![] };
    let sink_ptr: *mut c_void = &mut sink as *mut _ as *mut c_void;

    {
        let _lock = vienna_lock();
        unsafe {
            let fc = match FoldCompound::new(c_sequence.as_ptr(), md.as_ref()) {
                Some(fc) => fc,
                None => return vec![],
            };
            vrna_subopt_cb(fc.as_ptr(), threshold, Some(subopt_cb_fun as _), sink_ptr);

            // Repair `last_param_file` only if the bad write could have happened
            // (see the module header). Still inside the exclusive lock, so no
            // shared fold can observe a corrupted pointer.
            if DOS_BUG_PRESENT {
                let below_mfe = match mfe_raw {
                    Some(m) => sink.results.iter().any(|(_, e)| *e < m),
                    // No MFE to compare against: fall back to always repairing.
                    None => true,
                };
                if below_mfe {
                    DOS_REPAIRS.fetch_add(1, Ordering::Relaxed);
                    vrna_params_load_defaults();
                }
            }
        }
    }

    let mut resultholder: Vec<FoldResult> = sink
        .results
        .into_iter()
        .map(|(dots, energy)| {
            let (bp_x, bp_y) = dots_to_coordinates(&dots);
            FoldResult::create(None, energy, dots, bp_x, bp_y)
        })
        .collect();

    // When folding multiple sequences, only keep results where the rRNA strand
    // has base pairs (Python's process_fold_outputs multi_sequence branch).
    if sequences.len() > 1 {
        resultholder.retain(|result| {
            let dots = result.get_dots();
            if let Some(rrna_part) = dots.split('&').nth(1) {
                rrna_part.contains('(') || rrna_part.contains(')')
            } else {
                false
            }
        });
    }

    // Linux and Mac builds of ViennaRNA tie-break equal-energy structures
    // differently. Python sorts by the rounded energy *string* and then by the
    // bracket string; reproduce both keys so results are platform independent.
    resultholder.sort_by(|a, b| {
        energy_key(*a.get_d_g())
            .cmp(&energy_key(*b.get_d_g()))
            .then_with(|| a.get_dots().cmp(b.get_dots()))
    });

    resultholder
}

// Evaluate Fold for Energy ----------------
pub fn eval_structure(
    sequences: &Vec<&str>,
    dots: &str,
    temp: f32,
    dangles: &DanglesSetting,
) -> f64 {
    let joined = join_sequences(sequences);
    let c_sequence = match CString::new(joined) {
        Ok(s) => s,
        Err(_) => return 0.0,
    };
    let adj_dots = dots.replace('&', "");
    let c_dots = match CString::new(adj_dots) {
        Ok(s) => s,
        Err(_) => return 0.0,
    };
    let md = make_md(dangles, temp);

    let _lock = vienna_lock();
    let energy: c_float = unsafe {
        let fc = match FoldCompound::new(c_sequence.as_ptr(), md.as_ref()) {
            Some(fc) => fc,
            None => return 0.0,
        };
        vrna_eval_structure(fc.as_ptr(), c_dots.as_ptr())
    };

    // Round to 2 decimal places to match Python's ostir ViennaRNA.energy() behavior
    (energy as f64 * 100.0).round() / 100.0
}

// Utilities ----------------

pub fn coordinates_to_dots(strands: &Vec<&str>, bp_x: &Vec<usize>, bp_y: &Vec<usize>) -> String {
    // Shift so that the 1st position is 0. Positions are 1-indexed *only* when
    // dots_to_coordinates applied its shift (see the note there), so guard the
    // subtraction rather than underflowing on a 0-indexed input.
    let bp_x: Vec<usize> = bp_x.iter().map(|&pos| pos.saturating_sub(1)).collect();
    let bp_y: Vec<usize> = bp_y.iter().map(|&pos| pos.saturating_sub(1)).collect();

    let mut bracket_notation = Vec::new();
    let mut counter = 0;

    for (strand_number, &seq) in strands.iter().enumerate() {
        let seq_len = seq.len();
        if strand_number > 0 {
            bracket_notation.push('&');
        }
        for pos in counter..(seq_len + counter) {
            if bp_x.contains(&pos) {
                bracket_notation.push('(');
            } else if bp_y.contains(&pos) {
                bracket_notation.push(')');
            } else {
                bracket_notation.push('.');
            }
        }
        counter += seq_len;
    }

    bracket_notation.iter().collect::<String>()
}

pub fn dots_to_coordinates(dots_string: &str) -> (Vec<usize>, Vec<usize>) {
    let mut bp_x: Vec<usize> = vec![];
    let mut bp_y: Vec<usize> = vec![];

    for _ in 0..dots_string.matches(')').count() {
        bp_y.push(0); // Placeholder value to be replaced later
    }

    let mut last_nt_x_list: Vec<usize> = Vec::new();
    let mut num_strands = 0;

    for (pos, letter) in dots_string.chars().enumerate() {
        match letter {
            '.' => {}
            '(' => {
                bp_x.push(pos - num_strands);
                last_nt_x_list.push(pos - num_strands);
            }
            ')' => {
                // Malformed bracket notation must not panic: ViennaRNA output
                // reaches here straight from C, and this used to run inside the
                // subopt callback where unwinding would abort the process.
                let nt_x = match last_nt_x_list.pop() {
                    Some(v) => v,
                    None => {
                        eprintln!("Error! Unbalanced ')' in bracket notation.");
                        continue;
                    }
                };
                match bp_x.iter().position(|&x| x == nt_x) {
                    Some(nt_x_pos) if nt_x_pos < bp_y.len() => {
                        bp_y[nt_x_pos] = pos - num_strands;
                    }
                    _ => {
                        eprintln!("Error! Could not pair ')' in bracket notation.");
                        continue;
                    }
                }
            }
            '&' => {
                num_strands += 1;
            }
            _ => {
                eprintln!("Error! Invalid character in bracket notation.");
            }
        }
    }

    if !last_nt_x_list.is_empty() {
        eprintln!("Error! Leftover unpaired nucleotides when converting from bracket notation to numbered base pairs.");
    }

    // NOTE: the `> 1` guard looks like an off-by-one (a lone base pair keeps
    // 0-based coordinates) but it reproduces Python's
    // convert_bracket_to_numbered_pairs, which has the same guard at
    // ViennaRNA.py:202. Changing it here would silently diverge from the
    // reference implementation, so it stays; coordinates_to_dots tolerates the
    // 0-based case instead.
    if bp_y.len() > 1 {
        bp_x.iter_mut().for_each(|x| *x += 1); // Shift so that 1st position is 1
        bp_y.iter_mut().for_each(|y| *y += 1); // Shift so that 1st position is 1
    }

    (bp_x, bp_y)
}
