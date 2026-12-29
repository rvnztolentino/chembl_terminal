//! Presentation. Consumes the plain types from [`crate::domain`],
//! [`crate::analysis`] and [`crate::app`]; never performs I/O against ChEMBL.
//!
//! `text` is the renderer used by the CLI today. A ratatui front end can be
//! added beside it without the API layer learning that it exists.

pub mod json;
pub mod text;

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
