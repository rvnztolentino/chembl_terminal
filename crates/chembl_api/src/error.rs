use std::time::Duration;

use thiserror::Error;

/// The underlying error, for display and logging. Which type it is can change
/// between releases.
type Cause = Box<dyn std::error::Error + Send + Sync>;

/// Everything that can go wrong while talking to the ChEMBL web services.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum ApiError {
    #[error("`{0}` is not a usable ChEMBL identifier (expected e.g. CHEMBL941)")]
    InvalidChemblId(String),

    #[error("search term is empty")]
    EmptyQuery,

    #[error("invalid API base URL `{0}`: {1}")]
    InvalidBaseUrl(String, &'static str),

    #[error("user agent {0:?} holds something other than printable ASCII")]
    InvalidUserAgent(String),

    #[error("network error talking to {url}: {source}")]
    Transport {
        url: String,
        #[source]
        source: Cause,
    },

    #[error("ChEMBL returned HTTP {status} for {url}")]
    HttpStatus { status: u16, url: String },

    #[error("ChEMBL is still returning HTTP {status} for {url} after {attempts} attempts")]
    RetriesExhausted {
        status: u16,
        url: String,
        /// Requests made for this URL.
        attempts: u32,
        /// Time spent waiting between them, `Retry-After` included.
        waited: Duration,
    },

    #[error("response body from {url} could not be read: {source}")]
    BodyRead {
        url: String,
        #[source]
        source: Cause,
    },

    #[error("response from {url} was not the JSON this program expects: {source}")]
    Decode {
        url: String,
        #[source]
        source: Cause,
    },
}

impl ApiError {
    /// True when retrying later could plausibly succeed.
    pub fn is_retryable(&self) -> bool {
        match self {
            Self::Transport { .. } | Self::BodyRead { .. } => true,
            Self::RetriesExhausted { .. } => true,
            Self::HttpStatus { status, .. } => *status == 429 || *status >= 500,
            _ => false,
        }
    }
}
