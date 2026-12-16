use crate::constants::*;
use crate::types::DanglesSetting;
use crate::vienna_wrapper::mfe;
use std::cmp::min;

/// Calculates the minimum free energy of the mRNA structure in the window around start_pos.
/// Returns the MFE energy in kcal/mol, or None if the fold failed.
///
/// Returns None rather than 0.0 on failure: a 0.0 here is indistinguishable
/// from a genuine zero-energy fold and would be published as a valid dG_mRNA,
/// skewing dG_total and the reported expression level.
pub fn calc_dg_mrna(mrna: &str, start_pos: usize, dangles: &DanglesSetting) -> Option<f64> {
    let begin = if start_pos > CUTOFF { start_pos - CUTOFF } else { 0 };
    let end = min(mrna.len(), start_pos + CUTOFF);
    let trimmed = &mrna[begin..end];
    let seqs = vec![trimmed];
    match mfe(&seqs, "", DEFAULT_TEMP, dangles) {
        Ok(fold) => {
            // Round to 2 decimal places to match Python's ostir ViennaRNA.mfe() behavior
            Some((*fold.get_d_g() as f64 * 100.0).round() / 100.0)
        }
        Err(e) => {
            eprintln!("Warning: mRNA fold failed at position {start_pos}: {e}");
            None
        }
    }
}

// NOTE: the spacing penalty lives in hybridization::calc_dg_spacing, which also
// guards against a non-finite aligned spacing. A second copy used to live here
// without that guard; it was unused and has been removed to stop the two
// diverging.
