use crate::types::{DanglesSetting, FoldResult};
use librna_sys::{
    vrna_eval_structure, vrna_fold_compound, vrna_fold_compound_free, vrna_md_set_default,
    vrna_md_t, vrna_mfe, vrna_params_load_defaults, vrna_subopt_cb,
};
use std::error::Error;
use std::ffi::{c_char, c_double, c_float, c_void, CStr, CString};
use std::sync::{Mutex, MutexGuard};

// ViennaRNA thread-safety notes:
//
// vrna_mfe and vrna_eval_structure are safe to call concurrently when each
// caller creates its own vrna_fold_compound_t — they do not write to shared
// global state under normal operation.
//
// vrna_subopt_cb is NOT thread-safe: it writes to the PUBLIC global array
// `density_of_states[MAXDOS+1]` on every result.  In ViennaRNA < 2.8.0 it also
// has a bug where a structure re-evaluated under a different dangle model than
// the one used for the MFE can produce a negative bucket index (e = -1),
// writing one word before the array and corrupting the adjacent
// `last_param_file` global pointer.  A subsequent call to vrna_fold_compound
// will then crash inside strncpy trying to copy from that invalid address.
//
// Fixed upstream in ViennaRNA 2.8.0 (commit bc6daf65, released 2026-11-06),
// which clamps negative indices to 0 and memsets the array per call.  See
// https://github.com/ViennaRNA/ViennaRNA/issues/291.
//
// We still support ViennaRNA 2.6.4-2.7.2, so the hardening below stays:
//  1. Hold VIENNA_LOCK for the entire subopt call so density_of_states writes
//     and the potential corruption of last_param_file are serialised against
//     any concurrent mfe / eval_structure caller that would read last_param_file
//     inside vrna_fold_compound.
//  2. While still holding the lock, call vrna_params_load_defaults() after
//     vrna_subopt_cb returns.  This resets last_param_file to a valid heap
//     string ("RNA - Turner 2004") so that the corrupted value never escapes
//     the critical section.
//
// mfe and eval_structure also acquire the lock so they are protected against a
// concurrent subopt that might corrupt last_param_file between their lock
// acquisition and the vrna_fold_compound call inside them.
//
// NOTE: because the lock spans essentially all the work done per start codon,
// --threads currently buys very little.  Narrowing the lock to subopt alone is
// only safe once ViennaRNA >= 2.8.0 is a hard requirement.
static VIENNA_LOCK: Mutex<()> = Mutex::new(());

/// Acquire the ViennaRNA lock, tolerating poisoning.
///
/// The data guarded is ViennaRNA's C global state, not Rust data, so a panic
/// in another thread leaves nothing logically inconsistent on our side.
/// Without this, one panicking fold would fail every later call in the run.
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

    let _lock = vienna_lock();
    let joined = join_sequences(sequences);
    let c_sequence = CString::new(joined.clone())?;
    let md = make_md(dangles, temp);
    let mut dot_vec = vec![0u8; joined.len() + 1];
    let (result, dot_string) = unsafe {
        let fc = FoldCompound::new(c_sequence.as_ptr(), md.as_ref())
            .ok_or("ViennaRNA failed to create a fold compound")?;
        let dot_ptr = dot_vec.as_mut_ptr() as *mut c_char;
        let result = vrna_mfe(fc.as_ptr(), dot_ptr);
        let dot_cstr = CStr::from_ptr(dot_ptr as *const c_char);
        let dot_string = dot_cstr.to_str()?.to_owned();
        (result, dot_string)
    };
    let coordinates = dots_to_coordinates(&dot_string);
    // Round to 2 decimal places to match Python's ViennaRNA.mfe()
    let result_rounded = (result as f64 * 100.0).round() as f32 / 100.0;
    Ok(FoldResult::create(
        Some(sequences),
        result_rounded,
        dot_string,
        coordinates.0,
        coordinates.1,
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
    // which otherwise prints a warning. Done before taking the lock, since mfe
    // acquires it itself.
    let mfe_energy = mfe(sequences, "", temp, dangles)
        .map(|r| *r.get_d_g() as f64)
        .unwrap_or(0.0);

    // Python: int((energy_gap + 2.481) * 100) — int() truncates toward zero.
    let mut threshold: i32 = ((energy_gap as f64 + 2.481) * 100.0) as i32;
    if threshold as f64 + mfe_energy * 100.0 > 10_000_000.0 {
        threshold = -1;
    }

    let _lock = vienna_lock();
    let joined = join_sequences(sequences);
    let c_sequence = match CString::new(joined) {
        Ok(s) => s,
        Err(_) => return vec![],
    };
    let md = make_md(dangles, temp);

    let mut sink = SuboptSink { results: vec![] };
    let sink_ptr: *mut c_void = &mut sink as *mut _ as *mut c_void;

    unsafe {
        let fc = match FoldCompound::new(c_sequence.as_ptr(), md.as_ref()) {
            Some(fc) => fc,
            None => return vec![],
        };
        vrna_subopt_cb(fc.as_ptr(), threshold, Some(subopt_cb_fun as _), sink_ptr);
        // Harden against the ViennaRNA < 2.8.0 density_of_states[-1] bug: if the
        // OOB write corrupted last_param_file, reset it to a valid pointer by
        // reloading the default energy parameters. This must happen while the
        // lock is still held so that no concurrent vrna_fold_compound call can
        // observe the corrupted value.
        vrna_params_load_defaults();
    }
    drop(_lock);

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
    let _lock = vienna_lock();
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
