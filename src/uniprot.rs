//! A small, polite client for the UniProt REST API.
//!
//! ChEMBL names the protein behind a target by its UniProt accession, and its
//! mutation strings (`T315I`) are numbered against UniProt's canonical
//! sequence. This module fetches that sequence, together with UniProt's own
//! description of what the protein does. ChEMBL serves the same sequences,
//! but not a description, so one request here covers both.
//!
//! Politeness matches the ChEMBL client: a descriptive `User-Agent`, one
//! request at a time, a minimum gap between requests, and `Retry-After` or
//! backoff on 429 and 5xx.
//!
//! # Licence
//!
//! UniProt data is CC BY 4.0 <https://creativecommons.org/licenses/by/4.0/>.
//! See [`CITATION`].

use std::thread;
use std::time::{Duration, Instant};

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Official base URL of the UniProt REST API.
pub const DEFAULT_BASE_URL: &str = "https://rest.uniprot.org";

/// Licence of the data this module returns.
pub const LICENSE_NAME: &str = "CC BY 4.0";
pub const LICENSE_URL: &str = "https://creativecommons.org/licenses/by/4.0/";

/// The citation UniProt asks for.
pub const CITATION: &str = "The UniProt Consortium. UniProt: the Universal Protein Knowledgebase \
in 2025. Nucleic Acids Res. 2025;53(D1):D609-D617. doi:10.1093/nar/gkae1010";

/// Fields asked of UniProt; the saved fixture was captured with this list.
const FIELDS: &str =
    "accession,reviewed,protein_name,gene_primary,organism_name,length,sequence,cc_function";

/// Accessions per request. UniProt allows more; this keeps a URL readable and
/// one failure small.
const MAX_ACCESSIONS: usize = 20;

const MAX_BODY_BYTES: u64 = 16 * 1024 * 1024;

#[derive(Debug, Error)]
pub enum UniprotError {
    #[error("`{0}` is not a UniProt accession (expected e.g. P00519)")]
    InvalidAccession(String),

    #[error("invalid UniProt base URL `{0}`: {1}")]
    InvalidBaseUrl(String, &'static str),

    #[error("network error talking to {url}: {source}")]
    Transport {
        url: String,
        #[source]
        source: Box<ureq::Error>,
    },

    #[error("UniProt returned HTTP {status} for {url}")]
    HttpStatus { status: u16, url: String },

    #[error("response from {url} was not the JSON this program expects: {source}")]
    Decode {
        url: String,
        #[source]
        source: serde_json::Error,
    },
}

impl UniprotError {
    pub fn is_retryable(&self) -> bool {
        match self {
            Self::Transport { .. } => true,
            Self::HttpStatus { status, .. } => *status == 429 || *status >= 500,
            _ => false,
        }
    }
}

/// One protein, as UniProt describes it.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct ProteinEntry {
    pub accession: String,
    /// Gene symbol, e.g. `ABL1`. `None` when UniProt records none.
    pub gene: Option<String>,
    /// Recommended protein name, e.g. `Tyrosine-protein kinase ABL1`.
    pub name: Option<String>,
    pub organism: Option<String>,
    /// True for a reviewed (Swiss-Prot) entry; unreviewed entries are
    /// predicted and their descriptions are less certain.
    pub reviewed: bool,
    /// UniProt's own account of what the protein does, verbatim.
    pub function: Option<String>,
    /// The canonical amino-acid sequence, one letter per residue.
    pub sequence: String,
    /// UniProt release the entry came from, e.g. `2026_04`.
    pub release: Option<String>,
}

impl ProteinEntry {
    /// Gene symbol if there is one, else the accession.
    pub fn short_label(&self) -> &str {
        match self.gene.as_deref() {
            Some(gene) if !gene.is_empty() => gene,
            _ => &self.accession,
        }
    }

    pub fn display_name(&self) -> &str {
        match self.name.as_deref() {
            Some(name) if !name.is_empty() => name,
            _ => &self.accession,
        }
    }

    /// Residues in the canonical sequence.
    pub fn length(&self) -> usize {
        self.sequence.len()
    }
}

/// Tunables for the HTTP client.
#[derive(Debug, Clone)]
pub struct UniprotConfig {
    pub base_url: String,
    pub user_agent: String,
    pub min_request_interval: Duration,
    pub max_retries: u32,
    pub initial_backoff: Duration,
    pub max_backoff: Duration,
    pub request_timeout: Duration,
}

impl UniprotConfig {
    pub fn new(user_agent: impl Into<String>) -> Self {
        Self {
            base_url: DEFAULT_BASE_URL.to_string(),
            user_agent: user_agent.into(),
            min_request_interval: Duration::from_millis(350),
            max_retries: 3,
            initial_backoff: Duration::from_secs(2),
            max_backoff: Duration::from_secs(30),
            request_timeout: Duration::from_secs(60),
        }
    }
}

/// Blocking UniProt client. One instance issues one request at a time.
pub struct UniprotClient {
    agent: ureq::Agent,
    config: UniprotConfig,
    last_request: Option<Instant>,
}

impl UniprotClient {
    pub fn new(config: UniprotConfig) -> Result<Self, UniprotError> {
        let base = validate_base_url(&config.base_url)?;
        let localhost_only_http = base.starts_with("http://");
        let agent_config = ureq::Agent::config_builder()
            .user_agent(config.user_agent.clone())
            .https_only(!localhost_only_http)
            .http_status_as_error(false)
            .max_redirects(3)
            .timeout_global(Some(config.request_timeout))
            .build();
        Ok(Self {
            agent: ureq::Agent::new_with_config(agent_config),
            config: UniprotConfig {
                base_url: base,
                ..config
            },
            last_request: None,
        })
    }

    pub fn base_url(&self) -> &str {
        &self.config.base_url
    }

    /// Fetch entries for `accessions`, in the order UniProt returns them.
    ///
    /// An accession UniProt does not know is simply absent from the result;
    /// the caller reports that rather than inventing an entry.
    pub fn proteins(&mut self, accessions: &[String]) -> Result<Vec<ProteinEntry>, UniprotError> {
        let mut wanted: Vec<String> = Vec::new();
        for accession in accessions {
            let accession = normalise_accession(accession)?;
            if !wanted.contains(&accession) {
                wanted.push(accession);
            }
        }
        let mut entries = Vec::new();
        for chunk in wanted.chunks(MAX_ACCESSIONS) {
            let url = format!(
                "{}/uniprotkb/accessions?accessions={}&fields={}&format=json",
                self.config.base_url,
                chunk.join("%2C"),
                encode(FIELDS)
            );
            let (body, release) = self.get_with_retries(&url)?;
            let list: RawEntryList =
                serde_json::from_str(&body).map_err(|source| UniprotError::Decode {
                    url: url.clone(),
                    source,
                })?;
            entries.extend(
                list.results
                    .into_iter()
                    .map(|raw| raw.into_domain(release.clone())),
            );
        }
        Ok(entries)
    }

    /// Returns the body and the `x-uniprot-release` header, which names the
    /// release the entries came from.
    fn get_with_retries(&mut self, url: &str) -> Result<(String, Option<String>), UniprotError> {
        let mut attempt = 0u32;
        loop {
            self.pace();
            match self.get_once(url) {
                Ok(outcome) => return Ok(outcome),
                Err((err, retry_after)) => {
                    if !err.is_retryable() || attempt >= self.config.max_retries {
                        return Err(err);
                    }
                    // What UniProt asks for, else backoff; capped either way.
                    let delay = retry_after.unwrap_or_else(|| {
                        let factor = 1u32 << attempt.min(16);
                        self.config.initial_backoff.saturating_mul(factor)
                    });
                    thread::sleep(delay.min(self.config.max_backoff));
                    attempt += 1;
                }
            }
        }
    }

    /// One HTTP exchange. A failure comes with the wait UniProt asked for in
    /// `Retry-After`, if any.
    fn get_once(
        &mut self,
        url: &str,
    ) -> Result<(String, Option<String>), (UniprotError, Option<Duration>)> {
        self.last_request = Some(Instant::now());
        let mut response = self
            .agent
            .get(url)
            // UniProt's cache can answer with a gzip body and no
            // `Content-Encoding` header, which no client can safely decode
            // (the bytes then fail as UTF-8). Asking for no compression at
            // all is the only reliable way to get the JSON back. These
            // responses are a few kilobytes, so little is lost.
            .header("Accept-Encoding", "identity")
            .header("Accept", "application/json")
            .call()
            .map_err(|source| {
                let error = UniprotError::Transport {
                    url: url.to_string(),
                    source: Box::new(source),
                };
                (error, None)
            })?;

        let status = response.status().as_u16();
        if !(200..300).contains(&status) {
            let error = UniprotError::HttpStatus {
                status,
                url: url.to_string(),
            };
            return Err((error, retry_after_delay(response.headers())));
        }
        let release = response
            .headers()
            .get("x-uniprot-release")
            .and_then(|value| value.to_str().ok())
            .map(|value| value.trim().to_string())
            .filter(|value| !value.is_empty());

        let body = response
            .body_mut()
            .with_config()
            .limit(MAX_BODY_BYTES)
            .read_to_string()
            .map_err(|source| {
                let error = UniprotError::Transport {
                    url: url.to_string(),
                    source: Box::new(source),
                };
                (error, None)
            })?;
        Ok((body, release))
    }

    fn pace(&mut self) {
        if let Some(last) = self.last_request {
            let elapsed = last.elapsed();
            if elapsed < self.config.min_request_interval {
                thread::sleep(self.config.min_request_interval - elapsed);
            }
        }
    }
}

fn retry_after_delay(headers: &ureq::http::HeaderMap) -> Option<Duration> {
    let value = headers.get("retry-after")?.to_str().ok()?;
    let seconds: u64 = value.trim().parse().ok()?;
    Some(Duration::from_secs(seconds))
}

/// Accept only a plausible UniProt accession, upper-cased.
///
/// This is what keeps a user-supplied string out of the URL: UniProt
/// accessions are 6 or 10 alphanumeric characters.
pub fn normalise_accession(raw: &str) -> Result<String, UniprotError> {
    let trimmed = raw.trim();
    let upper = trimmed.to_ascii_uppercase();
    let plausible = matches!(upper.len(), 6 | 10)
        && upper
            .bytes()
            .all(|b| b.is_ascii_uppercase() || b.is_ascii_digit())
        && upper.starts_with(|c: char| c.is_ascii_alphabetic());
    if plausible {
        Ok(upper)
    } else {
        Err(UniprotError::InvalidAccession(trimmed.to_string()))
    }
}

/// Require https, except for a loopback host, which keeps a local test server
/// usable without opening the door to plaintext traffic to the internet.
///
/// Returns the URL rebuilt from its parsed parts, without a trailing slash.
fn validate_base_url(raw: &str) -> Result<String, UniprotError> {
    let reject = |why| Err(UniprotError::InvalidBaseUrl(raw.to_string(), why));
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return reject("the URL is empty");
    }
    if trimmed.contains(['?', '#']) {
        return reject("the URL must not have a query or a fragment");
    }
    let Ok(uri) = trimmed.parse::<ureq::http::Uri>() else {
        return reject("not a valid URL");
    };
    let (Some(scheme), Some(authority)) = (uri.scheme_str(), uri.authority()) else {
        return reject("the URL must start with https://");
    };
    if let Some((_, host)) = authority.as_str().rsplit_once('@') {
        // The part before the @ may be a password, so it is not repeated.
        return Err(UniprotError::InvalidBaseUrl(
            format!("{scheme}://…@{host}"),
            "the URL must not contain a user name or password",
        ));
    }
    let host = authority.host();
    if host.is_empty() {
        return reject("no host");
    }
    let loopback = host.eq_ignore_ascii_case("localhost") || matches!(host, "127.0.0.1" | "[::1]");
    match scheme {
        "https" => {}
        "http" if loopback => {}
        "http" => return reject("plain http is allowed only for localhost"),
        _ => return reject("the URL must start with https://"),
    }
    Ok(format!(
        "{scheme}://{authority}{}",
        uri.path().trim_end_matches('/')
    ))
}

fn encode(value: &str) -> String {
    let mut out = String::with_capacity(value.len());
    for byte in value.bytes() {
        match byte {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'~' => {
                out.push(byte as char)
            }
            _ => out.push_str(&format!("%{byte:02X}")),
        }
    }
    out
}

// ------------------------------------------------------------------ raw JSON

/// The shapes below mirror real responses, saved in `tests/fixtures/`.
#[derive(Debug, Clone, Deserialize)]
struct RawEntryList {
    #[serde(default)]
    results: Vec<RawEntry>,
}

#[derive(Debug, Clone, Deserialize)]
struct RawEntry {
    #[serde(rename = "primaryAccession")]
    primary_accession: String,
    #[serde(default, rename = "entryType")]
    entry_type: Option<String>,
    #[serde(default, rename = "proteinDescription")]
    protein_description: Option<RawDescription>,
    #[serde(default)]
    genes: Vec<RawGene>,
    #[serde(default)]
    organism: Option<RawOrganism>,
    #[serde(default)]
    comments: Vec<RawComment>,
    #[serde(default)]
    sequence: Option<RawSequence>,
}

#[derive(Debug, Clone, Deserialize)]
struct RawDescription {
    #[serde(default, rename = "recommendedName")]
    recommended_name: Option<RawName>,
    #[serde(default, rename = "submissionNames")]
    submission_names: Vec<RawName>,
}

#[derive(Debug, Clone, Deserialize)]
struct RawName {
    #[serde(default, rename = "fullName")]
    full_name: Option<RawValue>,
}

#[derive(Debug, Clone, Deserialize)]
struct RawGene {
    #[serde(default, rename = "geneName")]
    gene_name: Option<RawValue>,
}

#[derive(Debug, Clone, Deserialize)]
struct RawOrganism {
    #[serde(default, rename = "scientificName")]
    scientific_name: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
struct RawComment {
    #[serde(default, rename = "commentType")]
    comment_type: Option<String>,
    /// Present when the text describes one isoform rather than the protein.
    #[serde(default)]
    molecule: Option<String>,
    #[serde(default)]
    texts: Vec<RawValue>,
}

#[derive(Debug, Clone, Deserialize)]
struct RawSequence {
    #[serde(default)]
    value: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
struct RawValue {
    #[serde(default)]
    value: Option<String>,
}

impl RawEntry {
    fn into_domain(self, release: Option<String>) -> ProteinEntry {
        let name = self.protein_description.and_then(|description| {
            let recommended = description
                .recommended_name
                .and_then(|name| name.full_name)
                .and_then(|value| value.value);
            recommended.or_else(|| {
                description
                    .submission_names
                    .into_iter()
                    .find_map(|name| name.full_name.and_then(|value| value.value))
            })
        });
        let function = self
            .comments
            .into_iter()
            .filter(|comment| comment.comment_type.as_deref() == Some("FUNCTION"))
            // An isoform-specific note is not a description of the protein.
            .filter(|comment| comment.molecule.is_none())
            .find_map(|comment| comment.texts.into_iter().find_map(|text| text.value));

        ProteinEntry {
            accession: self.primary_accession,
            gene: self
                .genes
                .into_iter()
                .find_map(|gene| gene.gene_name.and_then(|value| value.value))
                .filter(|gene| !gene.trim().is_empty()),
            name: name.filter(|name| !name.trim().is_empty()),
            organism: self
                .organism
                .and_then(|organism| organism.scientific_name)
                .filter(|organism| !organism.trim().is_empty()),
            reviewed: self
                .entry_type
                .as_deref()
                .is_some_and(|kind| kind.contains("reviewed") && !kind.contains("unreviewed")),
            function: function.filter(|text| !text.trim().is_empty()),
            sequence: self
                .sequence
                .and_then(|sequence| sequence.value)
                .unwrap_or_default(),
            release,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn accessions_are_validated_before_they_reach_a_url() {
        assert_eq!(
            normalise_accession("p00519").ok().as_deref(),
            Some("P00519")
        );
        assert_eq!(
            normalise_accession(" A0A024R161 ").ok().as_deref(),
            Some("A0A024R161")
        );
        for bad in [
            "P0051",
            "P005199",
            "../../etc/passwd",
            "P00519,P11274",
            "123456",
            "",
        ] {
            assert!(
                normalise_accession(bad).is_err(),
                "`{bad}` must be rejected"
            );
        }
    }

    #[test]
    fn only_https_or_loopback_bases_are_accepted() {
        assert!(validate_base_url("https://rest.uniprot.org").is_ok());
        assert!(validate_base_url("http://127.0.0.1:8080").is_ok());
        assert!(validate_base_url("http://rest.uniprot.org").is_err());
        assert!(validate_base_url("").is_err());
    }

    #[test]
    fn a_base_url_is_judged_by_its_real_host() {
        for (typed, used) in [
            ("http://[::1]:8080", "http://[::1]:8080"),
            ("http://LOCALHOST:1/x/", "http://LOCALHOST:1/x"),
            ("HTTP://127.0.0.1:8080", "http://127.0.0.1:8080"),
            (" HTTPS://example.org/api/ ", "https://example.org/api"),
        ] {
            assert_eq!(validate_base_url(typed).ok().as_deref(), Some(used));
        }
        for bad in [
            // The host is evil.com; what comes before the @ is a user name.
            "http://localhost:80@evil.com",
            "http://localhost@evil.com",
            "https://user:secret@example.org",
            "http://localhost.evil.com",
            "http://[::2]:8080",
            "http://127.0.0.1.evil.com",
            "https://",
            "https://:443",
            "https:///path",
            "https://example.org/api?key=1",
            "https://example.org/api#part",
            "example.org",
            "http://localhost\\@evil.com",
        ] {
            assert!(validate_base_url(bad).is_err(), "`{bad}` must be refused");
        }
    }

    #[test]
    fn a_password_in_a_refused_url_is_not_repeated() {
        let error = validate_base_url("https://user:secret@example.org")
            .expect_err("refused")
            .to_string();
        assert!(!error.contains("secret"), "{error}");
        assert!(error.contains("example.org"), "{error}");
    }
}
