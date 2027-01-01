//! Presentation. Consumes the plain types from [`chembl_api`],
//! [`crate::analysis`] and [`crate::app`]; never performs I/O against ChEMBL.
//!
//! `text` and `json` print a finished report; `tui` is the interactive
//! explorer.

pub mod json;
pub mod text;
pub mod tui;

use crate::analysis::{ActivityGroup, GroupKey, Section};
use crate::util::truncate_middle;
use chembl_api::{ActivityRecord, AssayType};

/// A single measurement with its relation, as ChEMBL reports it: not rounded.
pub(crate) fn exact_value(record: &ActivityRecord) -> String {
    let Some(value) = record.value else {
        return "no value".to_string();
    };
    let size = value.abs();
    let number = if size != 0.0 && !(1e-4..1e12).contains(&size) {
        format!("{value:e}")
    } else {
        value.to_string()
    };
    format!("{} {number}", record.relation.symbol())
}

/// The one-letter assay type for a table, or a dash where ChEMBL records none:
/// `U` is a code ChEMBL assigns, so it does not stand for a missing one.
pub(crate) fn assay_code(assay_type: &AssayType) -> &str {
    match assay_type.code() {
        "" => "—",
        code => code,
    }
}

/// The assay type in words, to follow "assay".
pub(crate) fn assay_name(assay_type: &AssayType) -> String {
    match assay_type.code() {
        "" => "type not recorded".to_string(),
        _ => assay_type.to_string(),
    }
}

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

/// The rows a renderer shows, in table order: at most `limit` from each
/// section, since the sections are read separately.
pub fn shown_rows(groups: &[ActivityGroup], limit: usize) -> Vec<usize> {
    let per_section = limit.max(1);
    Section::ALL
        .iter()
        .flat_map(|section| {
            groups
                .iter()
                .enumerate()
                .filter(move |(_, group)| group.section == *section)
                .map(|(row, _)| row)
                .take(per_section)
        })
        .collect()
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
    /// Columns the table has to fit. `None`, for output that is not going to a
    /// terminal, always gives the same layout.
    pub width: Option<usize>,
}

impl Default for RenderOptions {
    fn default() -> Self {
        Self {
            limit: 25,
            show_records: false,
            records_per_group: 10,
            width: None,
        }
    }
}
