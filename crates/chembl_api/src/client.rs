//! A deliberately polite, blocking client for the ChEMBL web services.
//!
//! Politeness rules implemented here:
//! * a descriptive `User-Agent`, which callers set to name their own program,
//! * one request at a time (no concurrency at all),
//! * a minimum interval between requests,
//! * one wait per retry on 429 and 5xx: `Retry-After`, or else a backoff that
//!   doubles,
//! * a smaller page, not the same one again, when ChEMBL is too slow,
//! * `only=` field selection so ChEMBL sends no more than is used,
//! * a hard cap on response body size.

use std::thread;
use std::time::{Duration, Instant};

use crate::domain::{ActivityRecord, AssayInfo, Compound, TargetDetail, TargetRef, TargetSummary};
use crate::error::ApiError;
/// A list response of a bulk lookup, and what its entries become.
trait Batched: serde::de::DeserializeOwned {
    type Item;

    /// Endpoint and the `__in` field that selects by ID.
    const ENDPOINT: &'static str;
    const ID_FIELD: &'static str;
    /// The `only=` list: never more than is used.
    const FIELDS: &'static str;

    fn into_items(self) -> Vec<Self::Item>;
}

impl Batched for RawTargetList {
    type Item = TargetSummary;

    const ENDPOINT: &'static str = "target";
    const ID_FIELD: &'static str = "target_chembl_id";
    const FIELDS: &'static str = TARGET_FIELDS;

    fn into_items(self) -> Vec<TargetSummary> {
        self.targets
            .into_iter()
            .map(RawTarget::into_summary)
            .collect()
    }
}

impl Batched for RawAssayList {
    type Item = AssayInfo;

    const ENDPOINT: &'static str = "assay";
    const ID_FIELD: &'static str = "assay_chembl_id";
    const FIELDS: &'static str = ASSAY_FIELDS;

    fn into_items(self) -> Vec<AssayInfo> {
        self.assays.into_iter().map(RawAssay::into_domain).collect()
    }
}

use crate::raw::{
    RawActivity, RawActivityList, RawAssay, RawAssayList, RawMolecule, RawMoleculeList, RawStatus,
    RawTarget, RawTargetList, SkipReason,
};

/// Official base URL of the ChEMBL data web services.
pub const DEFAULT_BASE_URL: &str = "https://www.ebi.ac.uk/chembl/api/data";

/// Largest page ChEMBL serves; asking for more is silently capped at 1000.
pub const MAX_PAGE_SIZE: u32 = 1000;

/// Smallest page [`ChemblClient::activities`] falls back to when ChEMBL is too
/// slow. Most of a query's time does not depend on the page size, so going
/// lower would add requests and save little.
const MIN_PAGE_SIZE: u32 = 250;

/// Cap on a single response body (ChEMBL pages of 1000 activities are ~1 MB).
const MAX_BODY_BYTES: u64 = 64 * 1024 * 1024;

/// Fields requested for a molecule. The SMILES is part of
/// `molecule_structures`, which ChEMBL only sends whole, molfile included:
/// about 3 KB a molecule.
const MOLECULE_FIELDS: &str = concat!(
    "molecule_chembl_id,pref_name,molecule_type,max_phase,molecule_hierarchy,",
    "molecule_properties,molecule_structures"
);

/// Fields requested for a target or an assay looked up in bulk.
const TARGET_FIELDS: &str = "target_chembl_id,pref_name,organism,target_type";
const ASSAY_FIELDS: &str = "assay_chembl_id,confidence_score,confidence_description,bao_label";

/// IDs per request for the bulk lookups. Measured against ChEMBL on
/// 2026-12-31: 50 IDs answer in about 7 s and 200 in 8-14 s, so a batch of
/// 200 is a little slower per request but needs four times fewer of them,
/// which is the larger saving. A batch ChEMBL is too slow for is halved,
/// down to one ID per request.
const MAX_BATCH_IDS: usize = 200;

/// Fields requested for an activity row.
const ACTIVITY_FIELDS: &str = concat!(
    "activity_id,molecule_chembl_id,parent_molecule_chembl_id,assay_chembl_id,assay_type,",
    "assay_variant_mutation,assay_variant_accession,standard_type,standard_relation,",
    "standard_value,standard_units,standard_upper_value,standard_text_value,pchembl_value,",
    "data_validity_comment,potential_duplicate,activity_comment,target_chembl_id,",
    "target_pref_name,target_organism,document_chembl_id,document_year"
);

/// Tunables for the HTTP client.
///
/// Start from [`ClientConfig::new`] with your own `User-Agent` and override
/// what you need:
///
/// ```
/// use chembl_api::ClientConfig;
///
/// let config = ClientConfig {
///     max_retries: 1,
///     ..ClientConfig::new("my_app/1.0 (+https://example.org/my_app)")
/// };
/// ```
#[derive(Debug, Clone)]
pub struct ClientConfig {
    /// Must be https, except for a loopback host.
    pub base_url: String,
    /// Sent verbatim with every request. Name your program and a way to
    /// reach you, in printable ASCII: [`ChemblClient::new`] refuses anything
    /// else.
    pub user_agent: String,
    /// Minimum gap between two requests.
    pub min_request_interval: Duration,
    /// Extra attempts after the first one, for retryable failures.
    pub max_retries: u32,
    /// First backoff wait; doubles each attempt.
    pub initial_backoff: Duration,
    /// Upper bound on any single wait, `Retry-After` included.
    pub max_backoff: Duration,
    /// End-to-end budget for one request, body included.
    pub request_timeout: Duration,
    /// Activities per request, clamped to 1..=[`MAX_PAGE_SIZE`]. A page that
    /// takes ChEMBL too long is asked for again at half the size, down to 250.
    pub page_size: u32,
}

impl ClientConfig {
    /// The default settings, identifying your program to ChEMBL.
    pub fn new(user_agent: impl Into<String>) -> Self {
        Self {
            base_url: DEFAULT_BASE_URL.to_string(),
            user_agent: user_agent.into(),
            min_request_interval: Duration::from_millis(350),
            max_retries: 3,
            initial_backoff: Duration::from_secs(2),
            max_backoff: Duration::from_secs(30),
            request_timeout: Duration::from_secs(120),
            page_size: MAX_PAGE_SIZE,
        }
    }
}

/// What ChEMBL says about itself, including the release the data came from.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct ChemblStatus {
    pub db_version: Option<String>,
    pub release_date: Option<String>,
    pub status: Option<String>,
}

/// Which activities to ask for.
#[derive(Debug, Clone)]
pub struct ActivityQuery {
    /// `standard_type` values, filtered server-side. Empty means no filter.
    /// ChEMBL matches them case-sensitively, so each is sent through
    /// [`canonical_standard_type`] first.
    pub standard_types: Vec<String>,
    /// Return at most this many records, so one compound cannot pull the
    /// database. [`ActivityFetch::truncated`] says when there were more.
    pub max_records: usize,
}

impl ActivityQuery {
    /// The types as they go into the request.
    fn sent_types(&self) -> Vec<&str> {
        self.standard_types
            .iter()
            .map(|t| canonical_standard_type(t))
            .filter(|t| !t.is_empty())
            .collect()
    }
}

/// ChEMBL's spelling of a common `standard_type`, whatever case it was typed
/// in: `ki` becomes `Ki`. A type not known here is returned as typed, only
/// trimmed, because its right spelling would be a guess.
pub fn canonical_standard_type(raw: &str) -> &str {
    let typed = raw.trim();
    KNOWN_STANDARD_TYPES
        .into_iter()
        .find(|known| known.eq_ignore_ascii_case(typed))
        .unwrap_or(typed)
}

/// Whether [`canonical_standard_type`] knows this type's spelling. A filter
/// for a type it does not know is sent exactly as typed, so an empty answer
/// may be a spelling mistake rather than an absence of data.
pub fn is_known_standard_type(raw: &str) -> bool {
    let typed = raw.trim();
    KNOWN_STANDARD_TYPES
        .iter()
        .any(|known| known.eq_ignore_ascii_case(typed))
}

/// The `standard_type` spellings this crate knows, as ChEMBL writes them.
/// Km is a substrate constant, not a potency, and ED50 is a dose: both are
/// here for the spelling alone.
const KNOWN_STANDARD_TYPES: [&str; 20] = [
    "Ki",
    "Kd",
    "Km",
    "IC50",
    "IC90",
    "EC50",
    "EC90",
    "AC50",
    "GI50",
    "CC50",
    "TC50",
    "LC50",
    "MIC",
    "MIC50",
    "MIC90",
    "MBC",
    "Potency",
    "Activity",
    "Inhibition",
    "ED50",
];

/// The outcome of paging through `/activity`.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct ActivityFetch {
    pub records: Vec<ActivityRecord>,
    /// `total_count` reported by ChEMBL for the query.
    pub total_count: Option<i64>,
    /// True when `max_records` left some of the records out.
    pub truncated: bool,
    /// Rows ChEMBL sent that could not be used, with the reason.
    pub skipped: Vec<(SkipReason, usize)>,
}

impl ActivityFetch {
    /// Number of rows skipped, for any reason.
    pub fn skipped_total(&self) -> usize {
        self.skipped.iter().map(|(_, n)| n).sum()
    }
}

/// Blocking ChEMBL client. One instance issues one request at a time.
pub struct ChemblClient {
    agent: ureq::Agent,
    config: ClientConfig,
    last_request: Option<Instant>,
}

impl ChemblClient {
    /// Build a client. Fails only when `base_url` or `user_agent` is not
    /// acceptable; no request is made.
    pub fn new(config: ClientConfig) -> Result<Self, ApiError> {
        let base = validate_base_url(&config.base_url)?;
        // ureq panics on a header value it cannot send.
        if !config.user_agent.bytes().all(|b| matches!(b, b' '..=b'~')) {
            return Err(ApiError::InvalidUserAgent(config.user_agent));
        }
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
            config: ClientConfig {
                base_url: base,
                ..config
            },
            last_request: None,
        })
    }

    /// The base URL in use, without a trailing slash.
    pub fn base_url(&self) -> &str {
        &self.config.base_url
    }

    /// `GET /status.json` — cheap, and it names the ChEMBL release.
    pub fn status(&mut self) -> Result<ChemblStatus, ApiError> {
        let url = format!("{}/status.json", self.config.base_url);
        let raw: RawStatus = self.get_json(&url)?;
        Ok(ChemblStatus {
            db_version: raw.chembl_db_version,
            release_date: raw.chembl_release_date,
            status: raw.status,
        })
    }

    /// Fetch one molecule by ChEMBL ID. `Ok(None)` means ChEMBL has no such ID.
    pub fn molecule_by_id(&mut self, chembl_id: &str) -> Result<Option<Compound>, ApiError> {
        let id = normalise_chembl_id(chembl_id)?;
        let url = format!(
            "{}/molecule/{}.json?only={}",
            self.config.base_url,
            id,
            encode(MOLECULE_FIELDS)
        );
        match self.get_json_opt::<RawMolecule>(&url)? {
            Some(raw) => Ok(Some(raw.into_domain())),
            None => Ok(None),
        }
    }

    /// Resolve a free-text name to compounds: preferred name first, then
    /// synonyms (trade names such as "Gleevec").
    ///
    /// Returns every match so the caller can show the user that the term was
    /// ambiguous rather than silently picking one.
    pub fn molecules_by_name(&mut self, name: &str, limit: u32) -> Result<Vec<Compound>, ApiError> {
        let name = name.trim();
        if name.is_empty() {
            return Err(ApiError::EmptyQuery);
        }

        let by_pref_name =
            self.molecule_search("pref_name__iexact", name, limit.clamp(1, MAX_PAGE_SIZE))?;
        if !by_pref_name.is_empty() {
            return Ok(by_pref_name);
        }

        self.molecule_search(
            "molecule_synonyms__molecule_synonym__iexact",
            name,
            limit.clamp(1, MAX_PAGE_SIZE),
        )
    }

    fn molecule_search(
        &mut self,
        field: &str,
        value: &str,
        limit: u32,
    ) -> Result<Vec<Compound>, ApiError> {
        let url = format!(
            "{}/molecule.json?{}={}&limit={}&only={}",
            self.config.base_url,
            field,
            encode(value),
            limit,
            encode(MOLECULE_FIELDS)
        );
        let list: RawMoleculeList = self.get_json(&url)?;
        Ok(list
            .molecules
            .into_iter()
            .map(RawMolecule::into_domain)
            .collect())
    }

    /// Fetch one target by ChEMBL ID.
    pub fn target_by_id(&mut self, chembl_id: &str) -> Result<Option<TargetRef>, ApiError> {
        let id = normalise_chembl_id(chembl_id)?;
        let url = format!(
            "{}/target/{}.json?only={}",
            self.config.base_url,
            id,
            encode("target_chembl_id,pref_name,organism,target_type")
        );
        Ok(self.get_json_opt::<RawTarget>(&url)?.map(|raw| TargetRef {
            chembl_id: raw.target_chembl_id,
            pref_name: raw.pref_name,
            organism: raw.organism.filter(|o| !o.trim().is_empty()),
        }))
    }

    /// Fetch one target with the proteins behind it.
    ///
    /// Unlike [`Self::target_by_id`] this asks for the whole target record,
    /// since the UniProt accessions live in its `target_components`.
    pub fn target_detail(&mut self, chembl_id: &str) -> Result<Option<TargetDetail>, ApiError> {
        let id = normalise_chembl_id(chembl_id)?;
        let url = format!("{}/target/{}.json", self.config.base_url, id);
        Ok(self
            .get_json_opt::<RawTarget>(&url)?
            .map(RawTarget::into_detail))
    }

    /// Look several targets up at once, for their `target_type`.
    ///
    /// IDs are sent in batches (see the module's `MAX_BATCH_IDS`), and a
    /// batch ChEMBL is too slow for is asked for again in halves, down to one
    /// ID per request. An ID ChEMBL does not know is absent from the answer
    /// rather than an error, and the order follows ChEMBL's.
    pub fn targets(&mut self, chembl_ids: &[String]) -> Result<Vec<TargetSummary>, ApiError> {
        self.in_batches::<RawTargetList>(chembl_ids)
    }

    /// Look several assays up at once, for ChEMBL's confidence score.
    ///
    /// Batched like [`Self::targets`]. The activity rows do not carry the
    /// score, so this costs one request per batch of assays.
    pub fn assays(&mut self, chembl_ids: &[String]) -> Result<Vec<AssayInfo>, ApiError> {
        self.in_batches::<RawAssayList>(chembl_ids)
    }

    /// Ask for `chembl_ids` a batch at a time, halving a batch ChEMBL is too
    /// slow for, and concatenate what comes back.
    fn in_batches<T: Batched>(&mut self, chembl_ids: &[String]) -> Result<Vec<T::Item>, ApiError> {
        let mut ids: Vec<String> = Vec::with_capacity(chembl_ids.len());
        for id in chembl_ids {
            let id = normalise_chembl_id(id)?;
            if !ids.contains(&id) {
                ids.push(id);
            }
        }

        let mut found: Vec<T::Item> = Vec::with_capacity(ids.len());
        let mut batch = MAX_BATCH_IDS;
        let mut start = 0usize;
        while start < ids.len() {
            let end = (start + batch).min(ids.len());
            let url = format!(
                "{}/{}.json?{}__in={}&limit={}&only={}",
                self.config.base_url,
                T::ENDPOINT,
                T::ID_FIELD,
                encode(&ids[start..end].join(",")),
                batch,
                encode(T::FIELDS)
            );
            // Strictly shrinking, so this cannot go on forever; at one ID a
            // batch the normal retry rules take over.
            let can_shrink = batch > 1;
            let mut waited = Duration::ZERO;
            let body = match self.get_with_retries(&url, can_shrink, &mut waited) {
                Ok(body) => body.ok_or_else(|| not_found(&url))?,
                Err(failure) if failure.too_slow && can_shrink => {
                    batch = (batch / 2).max(1);
                    continue;
                }
                Err(failure) => return Err(failure.error),
            };
            let page: T = decode(&url, &body)?;
            found.extend(page.into_items());
            start = end;
        }
        Ok(found)
    }

    /// Page through every activity for a compound, in `activity_id` order so
    /// paging is stable, de-duplicating by `activity_id`.
    ///
    /// Given a parent compound, this returns the records of all its forms,
    /// salts included; [`ActivityRecord::molecule_chembl_id`] says which form
    /// was tested. An ID that is no record's parent, such as a salt's, returns
    /// the records of that form alone. Finding that out costs one more
    /// request.
    ///
    /// When a page takes ChEMBL too long (HTTP 504, or no answer within
    /// [`ClientConfig::request_timeout`]), it is asked for again at half the
    /// size, and the rest of the walk keeps that size.
    ///
    /// `progress` is called after each page with the records held so far and
    /// ChEMBL's reported total.
    pub fn activities(
        &mut self,
        molecule_chembl_id: &str,
        query: &ActivityQuery,
        mut progress: impl FnMut(usize, Option<i64>),
    ) -> Result<ActivityFetch, ApiError> {
        let id = normalise_chembl_id(molecule_chembl_id)?;
        // No page needs to be larger than the whole answer may be.
        let most_wanted = u32::try_from(query.max_records).unwrap_or(MAX_PAGE_SIZE);
        let mut page_size = self
            .config
            .page_size
            .min(most_wanted)
            .clamp(1, MAX_PAGE_SIZE);

        let types = query.sent_types();
        let type_filter = if types.is_empty() {
            String::new()
        } else {
            format!("&standard_type__in={}", encode(&types.join(",")))
        };

        let mut records: Vec<ActivityRecord> = Vec::new();
        let mut seen_ids: std::collections::HashSet<i64> = std::collections::HashSet::new();
        let mut skipped: Vec<(SkipReason, usize)> = Vec::new();
        let mut total_count = None;
        let mut offset = 0usize;
        let mut truncated = false;
        let mut id_field = "parent_molecule_chembl_id";
        // Time spent waiting to get the current page, at any size.
        let mut waited = Duration::ZERO;

        loop {
            let url = format!(
                "{}/activity.json?{}={}{}&order_by=activity_id&limit={}&offset={}&only={}",
                self.config.base_url,
                id_field,
                encode(&id),
                type_filter,
                page_size,
                offset,
                encode(ACTIVITY_FIELDS)
            );
            // The size strictly shrinks towards the minimum, where the normal
            // retry rules take over, so this cannot go on forever.
            let can_shrink = page_size > MIN_PAGE_SIZE;
            let body = match self.get_with_retries(&url, can_shrink, &mut waited) {
                Ok(body) => body.ok_or_else(|| not_found(&url))?,
                Err(failure) if failure.too_slow && can_shrink => {
                    page_size = (page_size / 2).max(MIN_PAGE_SIZE);
                    continue;
                }
                Err(failure) => return Err(failure.error),
            };
            waited = Duration::ZERO;
            let page: RawActivityList = decode(&url, &body)?;
            total_count = page.page_meta.total_count.or(total_count);

            let returned = page.activities.len();
            if returned == 0 && offset == 0 && id_field == "parent_molecule_chembl_id" {
                // Nothing names this ID as its parent, which is not the same
                // as there being nothing: ask for the ID itself.
                id_field = "molecule_chembl_id";
                continue;
            }
            for raw in page.activities {
                match RawActivity::into_domain(raw) {
                    Ok(record) => {
                        if seen_ids.insert(record.activity_id) {
                            records.push(record);
                        }
                    }
                    Err(reason) => count_skip(&mut skipped, reason),
                }
            }
            let cut = records.len() > query.max_records;
            records.truncate(query.max_records);
            progress(records.len(), total_count);

            if returned == 0 {
                break;
            }
            offset += returned;

            if records.len() >= query.max_records {
                truncated = cut || total_count.is_none_or(|total| (offset as i64) < total);
                break;
            }
            if page.page_meta.next.is_none() {
                break;
            }
            if let Some(total) = total_count
                && offset as i64 >= total
            {
                break;
            }
        }

        Ok(ActivityFetch {
            records,
            total_count,
            truncated,
            skipped,
        })
    }

    /// Issue a GET, retrying retryable failures, and decode the JSON body.
    fn get_json<T: serde::de::DeserializeOwned>(&mut self, url: &str) -> Result<T, ApiError> {
        self.get_json_opt(url)?.ok_or_else(|| not_found(url))
    }

    /// As [`Self::get_json`], but a 404 becomes `Ok(None)`.
    fn get_json_opt<T: serde::de::DeserializeOwned>(
        &mut self,
        url: &str,
    ) -> Result<Option<T>, ApiError> {
        let mut waited = Duration::ZERO;
        match self.get_with_retries(url, false, &mut waited) {
            Ok(Some(body)) => decode(url, &body).map(Some),
            Ok(None) => Ok(None),
            Err(failure) => Err(failure.error),
        }
    }

    /// `Ok(None)` is a 404. With `stop_when_slow`, a request that took too
    /// long is handed back instead of being retried unchanged. Every wait is
    /// added to `waited`.
    fn get_with_retries(
        &mut self,
        url: &str,
        stop_when_slow: bool,
        waited: &mut Duration,
    ) -> Result<Option<String>, Failure> {
        let mut attempt = 0u32;

        loop {
            self.pace();
            let mut failure = match self.get_once(url) {
                Ok(outcome) => return Ok(outcome),
                Err(failure) => failure,
            };
            if !failure.error.is_retryable() {
                return Err(failure);
            }
            if stop_when_slow && failure.too_slow {
                // Another request follows, so a wait ChEMBL asked for counts.
                if let Some(delay) = failure.retry_after {
                    self.wait(delay, waited);
                }
                return Err(failure);
            }
            if attempt >= self.config.max_retries {
                if let ApiError::HttpStatus { status, .. } = failure.error {
                    failure.error = ApiError::RetriesExhausted {
                        status,
                        url: url.to_string(),
                        attempts: attempt + 1,
                        waited: *waited,
                    };
                }
                return Err(failure);
            }
            let delay = failure
                .retry_after
                .unwrap_or_else(|| self.backoff_for(attempt));
            self.wait(delay, waited);
            attempt += 1;
        }
    }

    /// Sleep for `delay`, capped so a bad `Retry-After` cannot park the
    /// program for an hour.
    fn wait(&self, delay: Duration, waited: &mut Duration) {
        let delay = delay.min(self.config.max_backoff);
        thread::sleep(delay);
        *waited += delay;
    }

    fn backoff_for(&self, attempt: u32) -> Duration {
        let factor = 1u32 << attempt.min(16);
        self.config
            .initial_backoff
            .saturating_mul(factor)
            .min(self.config.max_backoff)
    }

    /// One HTTP exchange. `Ok(None)` is a 404.
    fn get_once(&mut self, url: &str) -> Result<Option<String>, Failure> {
        self.last_request = Some(Instant::now());

        let mut response = self
            .agent
            .get(url)
            .header("Accept", "application/json")
            .call()
            .map_err(|source| Failure {
                too_slow: matches!(source, ureq::Error::Timeout(_)),
                retry_after: None,
                error: ApiError::Transport {
                    url: url.to_string(),
                    source: Box::new(source),
                },
            })?;

        let status = response.status().as_u16();
        if status == 404 {
            return Ok(None);
        }
        if !(200..300).contains(&status) {
            return Err(Failure {
                too_slow: status == 504,
                retry_after: retry_after_delay(response.headers()),
                error: ApiError::HttpStatus {
                    status,
                    url: url.to_string(),
                },
            });
        }

        response
            .body_mut()
            .with_config()
            .limit(MAX_BODY_BYTES)
            .read_to_string()
            .map(Some)
            .map_err(|source| Failure {
                too_slow: matches!(source, ureq::Error::Timeout(_)),
                retry_after: None,
                error: ApiError::BodyRead {
                    url: url.to_string(),
                    source: Box::new(source),
                },
            })
    }

    /// Keep at least `min_request_interval` between requests.
    fn pace(&mut self) {
        if let Some(last) = self.last_request {
            let elapsed = last.elapsed();
            if elapsed < self.config.min_request_interval {
                thread::sleep(self.config.min_request_interval - elapsed);
            }
        }
    }
}

/// Why one request did not work out.
struct Failure {
    error: ApiError,
    /// The answer took too long, here or behind ChEMBL's gateway, so asking
    /// for less may succeed where asking again would not.
    too_slow: bool,
    /// How long ChEMBL asked us to wait, uncapped.
    retry_after: Option<Duration>,
}

fn not_found(url: &str) -> ApiError {
    ApiError::HttpStatus {
        status: 404,
        url: url.to_string(),
    }
}

fn decode<T: serde::de::DeserializeOwned>(url: &str, body: &str) -> Result<T, ApiError> {
    serde_json::from_str(body).map_err(|source| ApiError::Decode {
        url: url.to_string(),
        source: Box::new(source),
    })
}

fn count_skip(skipped: &mut Vec<(SkipReason, usize)>, reason: SkipReason) {
    if let Some(entry) = skipped.iter_mut().find(|(r, _)| *r == reason) {
        entry.1 += 1;
    } else {
        skipped.push((reason, 1));
    }
}

fn retry_after_delay(headers: &ureq::http::HeaderMap) -> Option<Duration> {
    let value = headers.get("retry-after")?.to_str().ok()?;
    let seconds: u64 = value.trim().parse().ok()?;
    Some(Duration::from_secs(seconds))
}

/// Accept only a well-formed `CHEMBLnnn` identifier, upper-cased.
///
/// This is what keeps a user-supplied string out of the URL path: anything
/// that is not `CHEMBL` followed by digits is rejected before any request.
pub fn normalise_chembl_id(raw: &str) -> Result<String, ApiError> {
    let trimmed = raw.trim();
    let upper = trimmed.to_ascii_uppercase();
    let digits = match upper.strip_prefix("CHEMBL") {
        Some(rest) => rest,
        None => return Err(ApiError::InvalidChemblId(trimmed.to_string())),
    };
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return Err(ApiError::InvalidChemblId(trimmed.to_string()));
    }
    Ok(upper)
}

/// True when the term looks like a ChEMBL ID rather than a compound name.
pub fn looks_like_chembl_id(raw: &str) -> bool {
    normalise_chembl_id(raw).is_ok()
}

/// Require https, except for a loopback host, which keeps a local test server
/// usable without opening the door to plaintext traffic to the internet.
///
/// Returns the URL rebuilt from its parsed parts, without a trailing slash.
fn validate_base_url(raw: &str) -> Result<String, ApiError> {
    let reject = |why| Err(ApiError::InvalidBaseUrl(raw.to_string(), why));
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
        return Err(ApiError::InvalidBaseUrl(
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

/// Percent-encode one query-string component.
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chembl_ids_are_validated_before_they_reach_a_url() {
        assert_eq!(
            normalise_chembl_id("chembl941").ok().as_deref(),
            Some("CHEMBL941")
        );
        assert_eq!(
            normalise_chembl_id(" CHEMBL941 ").ok().as_deref(),
            Some("CHEMBL941")
        );
        for bad in [
            "CHEMBL",
            "CHEMBL9a",
            "../../etc/passwd",
            "CHEMBL941/../target",
            "imatinib",
            "",
        ] {
            assert!(
                normalise_chembl_id(bad).is_err(),
                "`{bad}` must be rejected"
            );
        }
    }

    #[test]
    fn every_type_the_app_names_has_chembls_spelling() {
        for (typed, chembl) in [
            ("ki", "Ki"),
            ("KD", "Kd"),
            ("ic50", "IC50"),
            ("ec50", "EC50"),
            ("potency", "Potency"),
            ("gi50", "GI50"),
            ("cc50", "CC50"),
            ("tc50", "TC50"),
            ("lc50", "LC50"),
            ("ac50", "AC50"),
            ("mic", "MIC"),
            ("mic50", "MIC50"),
            ("mic90", "MIC90"),
            ("mbc", "MBC"),
            ("km", "Km"),
            ("ic90", "IC90"),
            ("ec90", "EC90"),
            ("ed50", "ED50"),
            ("  Ki  ", "Ki"),
        ] {
            assert_eq!(canonical_standard_type(typed), chembl, "{typed}");
            assert!(is_known_standard_type(typed), "{typed}");
        }
        // Unknown: sent as typed, since its spelling would be a guess.
        assert_eq!(
            canonical_standard_type("residual activity"),
            "residual activity"
        );
        assert!(!is_known_standard_type("residual activity"));
        assert!(!is_known_standard_type(""));
    }

    #[test]
    fn query_components_are_percent_encoded() {
        assert_eq!(encode("Homo sapiens"), "Homo%20sapiens");
        assert_eq!(encode("Ki,Kd"), "Ki%2CKd");
        assert_eq!(encode("a&b=c"), "a%26b%3Dc");
        assert_eq!(encode("plain-ID_1.0~"), "plain-ID_1.0~");
    }

    #[test]
    fn only_https_or_loopback_bases_are_accepted() {
        assert!(validate_base_url("https://www.ebi.ac.uk/chembl/api/data").is_ok());
        assert_eq!(
            validate_base_url("https://example.org/api/")
                .ok()
                .as_deref(),
            Some("https://example.org/api")
        );
        assert!(validate_base_url("http://127.0.0.1:8080").is_ok());
        assert!(validate_base_url("http://localhost:1/x").is_ok());
        assert!(validate_base_url("http://www.ebi.ac.uk").is_err());
        assert!(validate_base_url("ftp://example.org").is_err());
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

    #[test]
    fn backoff_doubles_and_is_capped() {
        let client = ClientConfig {
            initial_backoff: Duration::from_secs(2),
            max_backoff: Duration::from_secs(10),
            ..ClientConfig::new("chembl_api-tests")
        };
        let client = ChemblClient::new(client).expect("client");
        assert_eq!(client.backoff_for(0), Duration::from_secs(2));
        assert_eq!(client.backoff_for(1), Duration::from_secs(4));
        assert_eq!(client.backoff_for(2), Duration::from_secs(8));
        assert_eq!(client.backoff_for(3), Duration::from_secs(10));
        assert_eq!(client.backoff_for(30), Duration::from_secs(10));
    }
}
