//! Presentation. Consumes the plain types from [`chembl_api`],
//! [`crate::analysis`] and [`crate::app`]; never performs I/O against ChEMBL.
//!
//! `text` and `json` print a finished report; `tui` is the interactive
//! explorer.

pub mod json;
pub mod text;
pub mod tui;

use crate::analysis::GroupKey;
use crate::util::truncate_middle;

/// A target's name with its mutant form in brackets, in at most `width`
/// columns. The name is shortened before the mutant is, since rows can differ
/// by the mutant alone.
pub(crate) fn target_label(key: &GroupKey, width: usize) -> String {
    let name = key.target.display_name();
    let Some(mutant) = key.mutant_label() else {
        return truncate_middle(name, width);
    };
    let suffix = format!(" ({mutant})");
    let room = width.saturating_sub(suffix.chars().count());
    if room < 4 {
        return truncate_middle(&format!("{name}{suffix}"), width);
    }
    format!("{}{suffix}", truncate_middle(name, room))
}

/// Rendering choices that do not change the numbers.
#[derive(Debug, Clone)]
pub struct RenderOptions {
    /// Maximum number of groups shown; the rest are counted in a footer line.
    pub limit: usize,
    /// Also print the individual records behind the shown groups.
    pub show_records: bool,
    /// Maximum records printed per group when `show_records` is set.
    pub records_per_group: usize,
    /// Terminal width used for truncation.
    pub width: usize,
}

impl Default for RenderOptions {
    fn default() -> Self {
        Self {
            limit: 25,
            show_records: false,
            records_per_group: 10,
            width: 120,
        }
    }
}
