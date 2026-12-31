//! A small, polite, blocking client for the [ChEMBL](https://www.ebi.ac.uk/chembl/)
//! REST API: compounds, targets and curated bioactivity records.
//!
//! ```no_run
//! use chembl_api::{ActivityQuery, ChemblClient, ClientConfig};
//!
//! # fn main() -> Result<(), chembl_api::ApiError> {
//! // Say who you are: EBI uses this to reach you if something goes wrong.
//! let config = ClientConfig::new("my_app/1.0 (+https://example.org/my_app)");
//! let mut client = ChemblClient::new(config)?;
//!
//! for compound in client.molecules_by_name("caffeine", 5)? {
//!     println!("{} {}", compound.chembl_id, compound.display_name());
//! }
//!
//! let query = ActivityQuery {
//!     standard_types: vec!["Ki".into(), "IC50".into()],
//!     max_records: 1_000,
//! };
//! let fetched = client.activities("CHEMBL113", &query, |_, _| {})?;
//! println!("{} records, partial: {}", fetched.records.len(), fetched.truncated);
//! # Ok(())
//! # }
//! ```
//!
//! # Reading the records correctly
//!
//! * [`ActivityRecord::relation`] says whether a value is exact or only a
//!   bound (`>`, `<`). Use [`ActivityRecord::has_exact_value`] before doing
//!   arithmetic on [`ActivityRecord::value`].
//! * Ki, Kd, IC50 and EC50 are different quantities, and
//!   [`ActivityRecord::units`] varies between records. Do not pool them.
//! * Missing fields are `None`, never filled in. Rows that cannot be used are
//!   counted in [`ActivityFetch::skipped`].
//!
//! # Data licence
//!
//! This crate is MIT licensed. The data it returns belongs to ChEMBL and is
//! licensed CC BY-SA 3.0, with attribution required; see the README.

mod client;
mod domain;
mod error;

/// The raw JSON shapes. Public only so this repository's tests can reach
/// them: not covered by semantic versioning.
#[doc(hidden)]
pub mod raw;

pub use client::{
    ActivityFetch, ActivityQuery, ChemblClient, ChemblStatus, ClientConfig, DEFAULT_BASE_URL,
    MAX_PAGE_SIZE, canonical_standard_type, is_known_standard_type, looks_like_chembl_id,
    normalise_chembl_id,
};
pub use domain::{
    ActivityRecord, AssayInfo, AssayType, Compound, CompoundProperties, Relation, TargetDetail,
    TargetProtein, TargetRef, TargetSummary,
};
pub use error::ApiError;
pub use raw::SkipReason;

/// Compiles the README's example as a doctest.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
