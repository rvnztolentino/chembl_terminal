//! Everything that talks to ChEMBL, and everything that parses its JSON.
//!
//! This module must not import from `src/ui`, and must not know that ratatui
//! exists. It hands out the plain types in [`crate::domain`].

pub mod client;
pub mod error;
pub mod raw;

pub use client::{
    ActivityFetch, ActivityQuery, ChemblClient, ChemblStatus, ClientConfig, DEFAULT_BASE_URL,
    MAX_PAGE_SIZE, default_user_agent, looks_like_chembl_id, normalise_chembl_id,
};
pub use error::ApiError;
pub use raw::SkipReason;
