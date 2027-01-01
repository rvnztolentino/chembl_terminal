//! Orchestration: resolve a compound, get its activities from the cache or
//! the network, and hand a plain report to the UI layer.

use std::collections::{BTreeMap, BTreeSet};
use std::time::Duration;

use serde::Serialize;
use thiserror::Error;

use crate::analysis::{
    ActivityGroup, Analysis, ConfidenceSummary, Filters, Section, TargetKinds, analyse,
    section_note,
};
use crate::cache::{Cache, CacheError, CachedCompound, CachedFetch, type_set_key};
use crate::protein::{Mutations, place};
use crate::uniprot::{ProteinEntry, UniprotClient, UniprotError};
use crate::util::now_unix;
use chembl_api::{
    ActivityFetch, ActivityQuery, ActivityRecord, ApiError, AssayInfo, ChemblClient, Compound,
    SkipReason, TargetDetail, TargetRef, looks_like_chembl_id, normalise_chembl_id,
};

#[derive(Debug, Error)]
pub enum AppError {
    #[error(transparent)]
    Api(#[from] ApiError),

    #[error(transparent)]
    Cache(#[from] CacheError),

    #[error("no compound in ChEMBL matches `{0}` (try a ChEMBL ID such as CHEMBL941)")]
    CompoundNotFound(String),

    #[error("`{query}` is not in the cache, and --offline forbids a network request")]
    OfflineMiss { query: String },

    #[error(
        "offline: the compound {chembl_id} is cached but its activities are not; run once online first"
    )]
    OfflineNoActivities { chembl_id: String },

    #[error("could not write JSON output: {0}")]
    Json(#[from] serde_json::Error),

    #[error(transparent)]
    Uniprot(#[from] UniprotError),

    #[error("ChEMBL has no target {0}")]
    TargetNotFound(String),

    #[error("offline: the protein for {0} is not in the cache; run once online first")]
    OfflineNoProtein(String),
}

/// Where the numbers in a report came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum DataSource {
    /// Fetched from the ChEMBL web services during this run.
    Network,
    /// Read from the local cache, which was fresh enough.
    Cache,
    /// Read from the cache because the network request failed.
    CacheAfterNetworkFailure,
}

impl DataSource {
    pub fn label(self) -> &'static str {
        match self {
            Self::Network => "ChEMBL web services (live)",
            Self::Cache => "local cache",
            Self::CacheAfterNetworkFailure => "local cache (network request failed)",
        }
    }
}

/// Everything needed to say where a number came from.
#[derive(Debug, Clone, Serialize)]
pub struct Provenance {
    pub source: DataSource,
    pub api_base: String,
    /// ChEMBL release the activity rows came from, when known.
    pub chembl_release: Option<String>,
    /// When the activity rows were fetched from ChEMBL (Unix seconds).
    pub fetched_at: i64,
    pub cache_path: Option<String>,
}

/// What the fetch itself produced, before any filtering.
#[derive(Debug, Clone, Serialize)]
pub struct FetchInfo {
    /// `total_count` ChEMBL reported for the query.
    pub total_count: Option<i64>,
    pub retrieved: usize,
    /// True when `--max-records` stopped the walk early: summaries below are
    /// then computed from part of the data only.
    pub truncated: bool,
    /// Rows ChEMBL sent that could not be used, by reason.
    pub skipped: Vec<SkippedRows>,
}

#[derive(Debug, Clone, Serialize)]
pub struct SkippedRows {
    pub reason: String,
    pub count: usize,
}

/// A finished, UI-agnostic answer to one compound query.
#[derive(Debug, Clone, Serialize)]
pub struct Report {
    pub query: String,
    pub compound: Compound,
    /// Other compounds that matched the same search term.
    pub other_matches: Vec<Compound>,
    /// The ID the activities were queried by (a salt's parent, if any); the
    /// records cover all of its forms.
    pub activity_molecule_chembl_id: String,
    pub analysis: Analysis,
    /// Every record read, before filtering. The renderers decide how many of
    /// these to show.
    #[serde(skip)]
    pub records: Vec<ActivityRecord>,
    #[serde(skip)]
    pub target_kinds: TargetKinds,
    pub fetch: FetchInfo,
    pub provenance: Provenance,
    /// How far `--assay-confidence=MIN` got; `None` without a minimum.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub confidence_filter: Option<ConfidenceFilter>,
    /// Things the user must know about these numbers.
    pub warnings: Vec<String>,
}

/// What `--assay-confidence=MIN` tested, section by section.
///
/// A section is tested in table order only until enough rows pass to fill the
/// table, so a row can be in the report without having been tested.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct ConfidenceFilter {
    pub minimum: i64,
    /// Rows of one section tested at most.
    pub rows_scanned_cap: usize,
    pub sections: Vec<SectionConfidence>,
}

/// One section's rows under `--assay-confidence=MIN`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct SectionConfidence {
    pub section: Section,
    /// Rows before the filter.
    pub n_rows: usize,
    /// Rows whose assays were asked about and held against the minimum.
    pub n_tested: usize,
    /// Tested rows that were kept.
    pub n_passed: usize,
    /// Of those, rows kept because no score is known, which is not a low one.
    pub n_passed_without_score: usize,
    /// Rows still in the report: those that passed, and any after them that
    /// were never tested.
    pub n_kept: usize,
}

/// Everything known about a compound before any filter is applied.
///
/// The records stay in memory, so changing a filter means calling
/// [`analyse`] again rather than asking ChEMBL again.
#[derive(Debug, Clone)]
pub struct Loaded {
    pub query: String,
    pub compound: Compound,
    /// Other compounds that matched the same search term.
    pub other_matches: Vec<Compound>,
    /// The ID the activities were queried by (a salt's parent, if any); the
    /// records cover all of its forms.
    pub activity_molecule_chembl_id: String,
    pub records: Vec<ActivityRecord>,
    /// ChEMBL's `target_type` for the targets in `records`, as far as it is
    /// known; a target missing here is reported as unknown, never guessed.
    pub target_kinds: TargetKinds,
    pub fetch: FetchInfo,
    pub provenance: Provenance,
    /// Things the user must know about these records.
    pub warnings: Vec<String>,
}

impl Loaded {
    /// Filter and summarise the records into a finished report.
    pub fn into_report(self, filters: &Filters) -> Report {
        Report {
            analysis: analyse(
                &self.records,
                &self.compound.chembl_id,
                &self.target_kinds,
                filters,
            ),
            records: self.records,
            target_kinds: self.target_kinds,
            query: self.query,
            compound: self.compound,
            other_matches: self.other_matches,
            activity_molecule_chembl_id: self.activity_molecule_chembl_id,
            fetch: self.fetch,
            provenance: self.provenance,
            confidence_filter: None,
            warnings: self.warnings,
        }
    }
}

/// One protein of a target, with the mutations ChEMBL recorded against it.
#[derive(Debug, Clone)]
pub struct TargetProteinInfo {
    /// Sequence and description, from UniProt.
    pub entry: ProteinEntry,
    /// How ChEMBL describes this component of the target.
    pub chembl_description: Option<String>,
    /// `SINGLE PROTEIN`, `FUSION PROTEIN`, ...
    pub relationship: Option<String>,
    /// Mutations seen in these records, checked against `entry.sequence`.
    pub mutations: Mutations,
}

/// The proteins behind one target, ready to show.
#[derive(Debug, Clone)]
pub struct ProteinInfo {
    pub target: TargetRef,
    /// ChEMBL's target type, e.g. `SINGLE PROTEIN` or `CELL-LINE`.
    pub target_type: Option<String>,
    pub proteins: Vec<TargetProteinInfo>,
    /// Accessions ChEMBL names for this target that UniProt did not return.
    pub unknown_accessions: Vec<String>,
    /// Mutations that could not be tied to one of the proteins above,
    /// because ChEMBL records no accession for them and the target has
    /// several proteins.
    pub unattributed: Vec<String>,
    pub source: DataSource,
    /// When the protein data was fetched (Unix seconds).
    pub fetched_at: i64,
    /// Things that went wrong without spoiling the answer.
    pub warnings: Vec<String>,
}

impl ProteinInfo {
    /// The UniProt release these sequences came from, when they agree.
    pub fn uniprot_release(&self) -> Option<&str> {
        let mut releases = self
            .proteins
            .iter()
            .filter_map(|protein| protein.entry.release.as_deref());
        let first = releases.next()?;
        releases.all(|other| other == first).then_some(first)
    }
}

/// Fetches protein sequences and descriptions, on demand.
///
/// Held apart from [`load_compound`] because the user asks for a protein long
/// after the records have loaded, and only for the targets they look at: one
/// ChEMBL request and one UniProt request per target, never a sweep of every
/// target a compound touches.
pub struct ProteinFetcher {
    client: Option<ChemblClient>,
    uniprot: Option<UniprotClient>,
    cache: Option<Cache>,
    /// Cached protein data older than this is refetched.
    pub max_age: Duration,
}

impl ProteinFetcher {
    pub fn new(
        client: Option<ChemblClient>,
        uniprot: Option<UniprotClient>,
        cache: Option<Cache>,
        max_age: Duration,
    ) -> Self {
        Self {
            client,
            uniprot,
            cache,
            max_age,
        }
    }

    /// Everything known about the proteins behind `target_chembl_id`.
    ///
    /// `variants` are the `(mutation, accession)` pairs ChEMBL recorded for
    /// this target among the loaded records; both come straight from the
    /// activity rows.
    pub fn load(
        &mut self,
        target_chembl_id: &str,
        variants: &[(String, Option<String>)],
    ) -> Result<ProteinInfo, AppError> {
        let id = normalise_chembl_id(target_chembl_id)?;
        let mut warnings: Vec<String> = Vec::new();
        let (detail, detail_cached) = self.target_detail(&id, &mut warnings)?;

        // Everything from the cache is reported as cached, with the age of
        // its oldest piece; one fresh request makes the answer a live one.
        let mut cached_at: Option<i64> = detail_cached;
        let mut all_cached = detail_cached.is_some();
        let mut entries: Vec<ProteinEntry> = Vec::new();
        let mut unknown_accessions: Vec<String> = Vec::new();
        for protein in &detail.proteins {
            match self.protein_entry(&protein.accession, &mut warnings)? {
                Some((entry, entry_cached)) => {
                    all_cached &= entry_cached.is_some();
                    if let Some(when) = entry_cached {
                        cached_at = Some(cached_at.map_or(when, |oldest| oldest.min(when)));
                    }
                    entries.push(entry);
                }
                None => unknown_accessions.push(protein.accession.clone()),
            }
        }

        // A mutation with no accession belongs to the only protein there is;
        // with several, saying which would be a guess.
        let single = match detail.proteins.as_slice() {
            [only] => Some(only.accession.clone()),
            _ => None,
        };
        let mut unattributed: Vec<String> = Vec::new();
        let mut by_accession: Vec<(String, Vec<String>)> = Vec::new();
        for (mutation, accession) in variants {
            match accession.clone().or_else(|| single.clone()) {
                Some(accession) => match by_accession.iter_mut().find(|(a, _)| *a == accession) {
                    Some((_, mutations)) => {
                        if !mutations.contains(mutation) {
                            mutations.push(mutation.clone());
                        }
                    }
                    None => by_accession.push((accession, vec![mutation.clone()])),
                },
                None => {
                    if !unattributed.contains(mutation) {
                        unattributed.push(mutation.clone());
                    }
                }
            }
        }
        // A mutation attributed to a protein this target does not list is not
        // silently dropped.
        for (accession, mutations) in &by_accession {
            if !detail.proteins.iter().any(|p| p.accession == *accession) {
                for mutation in mutations {
                    let note = format!("{mutation} (recorded against {accession})");
                    if !unattributed.contains(&note) {
                        unattributed.push(note);
                    }
                }
            }
        }

        let proteins = detail
            .proteins
            .iter()
            .filter_map(|protein| {
                let entry = entries
                    .iter()
                    .find(|entry| entry.accession == protein.accession)?;
                let mutations = by_accession
                    .iter()
                    .find(|(accession, _)| *accession == protein.accession)
                    .map(|(_, mutations)| place(mutations, &entry.sequence))
                    .unwrap_or_default();
                Some(TargetProteinInfo {
                    entry: entry.clone(),
                    chembl_description: protein.description.clone(),
                    relationship: protein.relationship.clone(),
                    mutations,
                })
            })
            .collect();

        let (source, fetched_at) = match cached_at.filter(|_| all_cached) {
            Some(when) => (DataSource::Cache, when),
            None => (DataSource::Network, now_unix()),
        };

        Ok(ProteinInfo {
            target: detail.target,
            target_type: detail.target_type,
            proteins,
            unknown_accessions,
            unattributed,
            source,
            fetched_at,
            warnings,
        })
    }

    /// The target and its accessions; `Some(when)` means it came from the
    /// cache, fetched then.
    fn target_detail(
        &mut self,
        id: &str,
        warnings: &mut Vec<String>,
    ) -> Result<(TargetDetail, Option<i64>), AppError> {
        if let Some(cache) = self.cache.as_ref()
            && let Some((detail, fetched_at)) = cache.get_target_detail(id)?
            && (self.client.is_none() || now_unix() - fetched_at <= self.max_age.as_secs() as i64)
        {
            return Ok((detail, Some(fetched_at)));
        }
        let Some(client) = self.client.as_mut() else {
            return Err(AppError::OfflineNoProtein(id.to_string()));
        };
        let detail = client
            .target_detail(id)?
            .ok_or_else(|| AppError::TargetNotFound(id.to_string()))?;
        if let Some(cache) = self.cache.as_mut() {
            warn_if_unsaved(cache.put_target_detail(&detail), id, warnings);
        }
        Ok((detail, None))
    }

    /// One protein; `Some(when)` means it came from the cache, fetched then.
    /// The outer `None` means UniProt has no entry for that accession.
    fn protein_entry(
        &mut self,
        accession: &str,
        warnings: &mut Vec<String>,
    ) -> Result<Option<(ProteinEntry, Option<i64>)>, AppError> {
        if let Some(cache) = self.cache.as_ref()
            && let Some((entry, fetched_at)) = cache.get_protein(accession)?
            && (self.uniprot.is_none() || now_unix() - fetched_at <= self.max_age.as_secs() as i64)
        {
            return Ok(Some((entry, Some(fetched_at))));
        }
        let Some(uniprot) = self.uniprot.as_mut() else {
            return Err(AppError::OfflineNoProtein(accession.to_string()));
        };
        let entries = uniprot.proteins(&[accession.to_string()])?;
        let Some(entry) = entries
            .into_iter()
            .find(|entry| entry.accession == accession)
        else {
            return Ok(None);
        };
        if let Some(cache) = self.cache.as_ref() {
            warn_if_unsaved(cache.put_protein(&entry), accession, warnings);
        }
        Ok(Some((entry, None)))
    }
}

/// A cache that cannot be written to is a reason to warn, not to throw away
/// what was just downloaded.
fn warn_if_unsaved(outcome: Result<(), CacheError>, what: &str, warnings: &mut Vec<String>) {
    if let Err(error) = outcome {
        warnings.push(format!(
            "{what} could not be saved to the cache ({error}); the next run will fetch it again."
        ));
    }
}

/// The `(mutation, accession)` pairs ChEMBL recorded for one target.
pub fn variants_for_target<'a>(
    records: impl IntoIterator<Item = &'a ActivityRecord>,
    target_chembl_id: &str,
) -> Vec<(String, Option<String>)> {
    let mut variants: Vec<(String, Option<String>)> = Vec::new();
    for record in records {
        if record.target.chembl_id != target_chembl_id {
            continue;
        }
        let Some(mutation) = record
            .assay_variant_mutation
            .as_deref()
            .map(str::trim)
            .filter(|mutation| !mutation.is_empty())
        else {
            continue;
        };
        let entry = (
            mutation.to_string(),
            record
                .assay_variant_accession
                .as_deref()
                .map(str::trim)
                .filter(|accession| !accession.is_empty())
                .map(str::to_string),
        );
        if !variants.contains(&entry) {
            variants.push(entry);
        }
    }
    variants
}

/// How the run should treat the cache and the network.
#[derive(Debug, Clone)]
pub struct RunOptions {
    pub filters: Filters,
    pub max_records: usize,
    /// Cached data older than this triggers a refetch.
    pub max_age: Duration,
    /// Never touch the network.
    pub offline: bool,
    /// Ignore cached data and refetch.
    pub refresh: bool,
    /// Do not read from or write to the cache at all.
    pub no_cache: bool,
}

impl Default for RunOptions {
    fn default() -> Self {
        Self {
            filters: Filters::default(),
            max_records: 5_000,
            max_age: Duration::from_secs(7 * 86_400),
            offline: false,
            refresh: false,
            no_cache: false,
        }
    }
}

/// Resolve `query` and build a report, using cache and network per `options`.
pub fn run_compound(
    query: &str,
    options: &RunOptions,
    client: Option<&mut ChemblClient>,
    cache: Option<&mut Cache>,
    progress: impl FnMut(&str),
) -> Result<Report, AppError> {
    load_compound(query, options, client, cache, progress)
        .map(|loaded| loaded.into_report(&options.filters))
}

/// Resolve `query` and read its records, using cache and network per
/// `options`. Of the filters, only the measurement types matter here: they
/// decide what is asked of ChEMBL. Nothing is filtered out yet.
pub fn load_compound(
    query: &str,
    options: &RunOptions,
    client: Option<&mut ChemblClient>,
    cache: Option<&mut Cache>,
    mut progress: impl FnMut(&str),
) -> Result<Loaded, AppError> {
    let query = query.trim();
    if query.is_empty() {
        return Err(AppError::CompoundNotFound(String::new()));
    }

    let activity_query = ActivityQuery {
        standard_types: options.filters.activity_types.clone(),
        max_records: options.max_records,
    };

    let mut warnings: Vec<String> = Vec::new();
    let mut client = client;
    let mut cache = cache;

    // ------------------------------------------------------------- resolution
    let resolved = resolve_compound(
        query,
        options,
        client.as_deref_mut(),
        cache.as_deref_mut(),
        &mut warnings,
        &mut progress,
    )?;
    let compound = resolved.compound;
    let other_matches = resolved.other_matches;
    let activity_molecule_id = compound.activity_source_id().to_string();

    if activity_molecule_id != compound.chembl_id {
        warnings.push(format!(
            "{} is a salt or other form of {}; the records below cover every form of {}.",
            compound.chembl_id, activity_molecule_id, activity_molecule_id
        ));
    }

    // ------------------------------------------------------------- activities
    let stamp = match cache.as_deref() {
        Some(cache) => cache
            .covering_stamp(&activity_molecule_id, &activity_query)?
            .map(|(_, stamp)| stamp),
        None => None,
    };

    let use_cache = !options.refresh
        && stamp.as_ref().is_some_and(|s| {
            options.offline || (s.is_fresh(options.max_age) && s.holds_enough(options.max_records))
        });

    let read_cached = |cache: Option<&Cache>| -> Result<CachedFetch, AppError> {
        let cached = match cache {
            Some(cache) => cache.read_fetch(&activity_molecule_id, &activity_query)?,
            None => None,
        };
        cached.ok_or_else(|| AppError::OfflineNoActivities {
            chembl_id: activity_molecule_id.clone(),
        })
    };

    let (records, fetch, provenance_source, fetched_at, release) = if use_cache {
        let cached = read_cached(cache.as_deref())?;
        progress(&format!("{} record(s) from cache", cached.records.len()));
        from_cached_fetch(cached, DataSource::Cache, &activity_query, &mut warnings)
    } else if options.offline {
        return Err(AppError::OfflineNoActivities {
            chembl_id: activity_molecule_id,
        });
    } else {
        let client_ref = client.as_deref_mut().ok_or(AppError::OfflineNoActivities {
            chembl_id: activity_molecule_id.clone(),
        })?;
        let release = client_ref.status().ok().and_then(|s| s.db_version);

        progress("fetching activities from ChEMBL…");
        let outcome =
            client_ref.activities(&activity_molecule_id, &activity_query, |so_far, total| {
                match total {
                    Some(total) => progress(&format!("  {so_far} / {total} records")),
                    None => progress(&format!("  {so_far} records")),
                }
            });

        match outcome {
            Ok(fetched) => {
                let ActivityFetch {
                    records,
                    total_count,
                    truncated,
                    skipped,
                    ..
                } = fetched;
                if let Some(cache) = cache.as_deref_mut() {
                    let saved = cache.put_activities(
                        &activity_molecule_id,
                        &activity_query,
                        &records,
                        total_count,
                        !truncated,
                        release.as_deref(),
                    );
                    let what = format!("The records of {activity_molecule_id}");
                    warn_if_unsaved(saved, &what, &mut warnings);
                }
                let fetch = FetchInfo {
                    total_count,
                    retrieved: records.len(),
                    truncated,
                    skipped: skipped
                        .iter()
                        .map(|(reason, count)| SkippedRows {
                            reason: reason.as_str().to_string(),
                            count: *count,
                        })
                        .collect(),
                };
                (records, fetch, DataSource::Network, now_unix(), release)
            }
            Err(err) if err.is_retryable() && stamp.is_some() => {
                // The network is unavailable but the cache has an older copy:
                // use it, and say so rather than pretending it is current.
                warnings.push(format!(
                    "ChEMBL could not be reached ({err}); the numbers below are the cached copy."
                ));
                from_cached_fetch(
                    read_cached(cache.as_deref())?,
                    DataSource::CacheAfterNetworkFailure,
                    &activity_query,
                    &mut warnings,
                )
            }
            Err(err) => return Err(AppError::Api(err)),
        }
    };

    let target_kinds = load_target_kinds(
        &records,
        options,
        client.as_deref_mut(),
        cache.as_deref_mut(),
        &mut warnings,
        &mut progress,
    );

    warnings.extend(form_warnings(&compound.chembl_id, &records));
    if fetch.truncated {
        warnings.push(format!(
            "Only the first {} of {} record(s) were read (--max-records); every summary below is computed from part of the data.",
            fetch.retrieved,
            fetch
                .total_count
                .map(|t| t.to_string())
                .unwrap_or_else(|| "an unknown number".to_string())
        ));
    }
    for skipped in &fetch.skipped {
        warnings.push(format!(
            "{} record(s) returned by ChEMBL were unusable ({}) and are not counted below.",
            skipped.count, skipped.reason
        ));
    }

    Ok(Loaded {
        query: query.to_string(),
        compound,
        other_matches,
        activity_molecule_chembl_id: activity_molecule_id,
        records,
        target_kinds,
        fetch,
        provenance: Provenance {
            source: provenance_source,
            api_base: client
                .as_deref()
                .map(|c| c.base_url().to_string())
                .unwrap_or_else(|| "offline".to_string()),
            chembl_release: release,
            fetched_at,
            cache_path: cache.as_deref().map(|c| c.path().display().to_string()),
        },
        warnings,
    })
}

/// ChEMBL's `target_type` for every target in `records`.
///
/// Types come from the cache first, so a second run asks for nothing, unless
/// `--refresh` asks ChEMBL again. What is missing is fetched in batches; a
/// failure or being offline leaves those targets unknown, with a warning, and
/// never stops the report.
fn load_target_kinds(
    records: &[ActivityRecord],
    options: &RunOptions,
    client: Option<&mut ChemblClient>,
    cache: Option<&mut Cache>,
    warnings: &mut Vec<String>,
    progress: &mut impl FnMut(&str),
) -> TargetKinds {
    let wanted: Vec<String> = records
        .iter()
        .map(|record| record.target.chembl_id.as_str())
        .collect::<std::collections::BTreeSet<&str>>()
        .into_iter()
        .map(str::to_string)
        .collect();
    if wanted.is_empty() {
        return TargetKinds::default();
    }

    let mut kinds = TargetKinds::default();
    let mut cache = cache;
    let mut missing = wanted.clone();
    // --refresh asks ChEMBL again, here too.
    if let Some(cache) = cache.as_deref().filter(|_| !options.refresh) {
        match cache.get_target_types(&wanted) {
            Ok(known) => {
                for (id, kind) in &known {
                    kinds.insert(id.clone(), kind.as_deref());
                }
                missing.retain(|id| !known.iter().any(|(known, _)| known == id));
            }
            Err(error) => warnings.push(format!("Cached target types unreadable: {error}")),
        }
    }
    if missing.is_empty() {
        return kinds;
    }

    let Some(client) = client else {
        warnings.push(format!(
            "The target type of {} target(s) is not known{}, so those rows are listed under \"type not known\" rather than assumed to be proteins.",
            missing.len(),
            if options.offline { " (offline)" } else { "" }
        ));
        return kinds;
    };

    progress(&format!(
        "Looking up the type of {} target(s)...",
        missing.len()
    ));
    match client.targets(&missing) {
        Ok(found) => {
            for summary in &found {
                kinds.insert(summary.target.chembl_id.clone(), summary.target_type.as_deref());
            }
            if let Some(cache) = cache.as_mut()
                && let Err(error) = cache.put_target_types(&found)
            {
                warnings.push(format!("Target types were not cached: {error}"));
            }
            let absent = missing.len() - found.len();
            if absent > 0 {
                warnings.push(format!(
                    "ChEMBL returned no type for {absent} target(s); those rows are listed under \"type not known\"."
                ));
            }
        }
        Err(error) => warnings.push(format!(
            "Target types could not be fetched ({error}); {} row group(s) are listed under \"type not known\" rather than assumed to be proteins.",
            missing.len()
        )),
    }
    kinds
}

/// Rows looked up per request while filling a section under a minimum. One
/// request carries hundreds of assay IDs, so asking about a stretch of rows
/// at once costs no more requests than asking about one.
const ROWS_PER_LOOKUP: usize = 16;

/// Rows of one section scored at most, so a section of weak rows cannot turn
/// into a request for every row a compound has.
const ROWS_SCANNED_CAP: usize = 200;

/// Ask ChEMBL how firmly the assays behind the rows on show are tied to their
/// target, and record it on those rows.
///
/// `limit` is the renderer's own per-section limit, since only the rows a
/// reader will see are looked up: a compound can have thousands. Answers are
/// cached, so a second run with the flag asks for nothing.
///
/// Without a `minimum`, exactly the rows on show are scored. With one, the
/// rows that pass are decided before the renderer chooses what to show: each
/// section is walked in table order, scoring as it goes, until `limit` rows
/// pass or the section runs out. Rows below the minimum are removed and
/// counted in a note, so no unscored row can take a hidden row's place. A row
/// ChEMBL gives no score for is never read as a low score: it stays, shown
/// with `?`, and is counted in a note of its own.
pub fn add_assay_confidence(
    report: &mut Report,
    limit: usize,
    minimum: Option<i64>,
    client: Option<&mut ChemblClient>,
    cache: Option<&mut Cache>,
    progress: impl FnMut(&str),
) {
    let per_section = limit.max(1);
    let mut scores = AssayScores {
        known: BTreeMap::new(),
        looked_up: BTreeSet::new(),
        unanswered: BTreeSet::new(),
        client,
        cache,
        warnings: Vec::new(),
        progress,
    };

    // Which rows each section holds, in table order.
    let sections: Vec<(Section, Vec<usize>)> = Section::ALL
        .iter()
        .map(|&section| {
            let rows: Vec<usize> = report
                .analysis
                .groups
                .iter()
                .enumerate()
                .filter(|(_, group)| group.section == section)
                .map(|(row, _)| row)
                .collect();
            (section, rows)
        })
        .filter(|(_, rows)| !rows.is_empty())
        .collect();

    // One lookup for the rows a run without a minimum would show, so the
    // common case costs a single request for the whole table.
    let first: Vec<usize> = sections
        .iter()
        .flat_map(|(_, rows)| rows.iter().copied().take(per_section))
        .collect();
    scores.resolve(&assay_ids(&report.analysis.groups, &first));
    if minimum.is_none() {
        // Exactly the rows on show, which is what the flag's help promises.
        for row in first {
            if let Some(group) = report.analysis.groups.get_mut(row) {
                group.confidence = Some(scores.summarise(group));
            }
        }
        finish_confidence(
            report,
            &mut scores,
            None,
            &BTreeSet::new(),
            &BTreeSet::new(),
        );
        return;
    }
    let minimum = minimum.unwrap_or_default();

    // Rows below the minimum, and rows a capped section never asked about:
    // both leave the table, but they are counted apart, since only the first
    // is a statement about the assays.
    let mut hidden: BTreeSet<usize> = BTreeSet::new();
    let mut dropped: BTreeSet<usize> = BTreeSet::new();
    let rows_scanned_cap = per_section.max(ROWS_SCANNED_CAP);
    let mut tested: Vec<SectionConfidence> = Vec::new();
    for (section, rows) in &sections {
        let mut passed = 0;
        let mut walked = 0;
        let mut hidden_here = 0;
        let mut without_score = 0;
        // A section where almost everything is weak would otherwise be walked
        // to its end, which for a well-studied compound is a thousand rows
        // and a request for every one of them. Scoring stops here instead,
        // with a note, rather than asking ChEMBL about rows no one asked for.
        let scan = rows.len().min(rows_scanned_cap);
        while walked < scan && passed < per_section {
            let row = rows[walked];
            // Score the next stretch of rows together when this one has not
            // been looked up yet.
            if !scores.is_resolved(&report.analysis.groups[row]) {
                let end = (walked + per_section.max(ROWS_PER_LOOKUP)).min(scan);
                scores.resolve(&assay_ids(&report.analysis.groups, &rows[walked..end]));
            }
            let group = &mut report.analysis.groups[row];
            let summary = scores.summarise(group);
            // An unknown score is not a low score: such a row passes, and
            // says it was looked up and came back empty.
            let passes = summary.lowest.is_none_or(|lowest| lowest >= minimum);
            if summary.lowest.is_none() {
                without_score += 1;
            }
            group.confidence = Some(summary);
            if passes {
                passed += 1;
            } else {
                hidden.insert(row);
                hidden_here += 1;
            }
            walked += 1;
        }
        // The quota went unfilled only when scoring stopped at the cap. The
        // rows past that point were never looked up, so they are not shown
        // either: a row with no score must not take a scored row's place.
        let unscored = if passed < per_section {
            rows.len() - walked
        } else {
            0
        };
        if unscored > 0 {
            dropped.extend(rows[walked..].iter().copied());
            report.analysis.notes.push(format!(
                "{unscored} further row(s) under \"{}\" were not scored and are not shown: only {walked} of its rows were asked about, and {passed} of those reach {minimum} (--assay-confidence). Drop the minimum to see the whole section.",
                section.heading()
            ));
        }
        tested.push(SectionConfidence {
            section: *section,
            n_rows: rows.len(),
            n_tested: walked,
            n_passed: passed,
            n_passed_without_score: without_score,
            n_kept: rows.len() - hidden_here - unscored,
        });
    }

    let filter = ConfidenceFilter {
        minimum,
        rows_scanned_cap,
        sections: tested,
    };
    finish_confidence(report, &mut scores, Some(filter), &hidden, &dropped);
}

/// The assays behind `rows`, each once.
fn assay_ids(groups: &[ActivityGroup], rows: &[usize]) -> Vec<String> {
    let mut ids: Vec<String> = rows
        .iter()
        .filter_map(|&row| groups.get(row))
        .flat_map(|group| group.assay_ids.iter().cloned())
        .collect();
    ids.sort();
    ids.dedup();
    ids
}

/// Remove the rows below the minimum, restate the per-section counts the
/// notes gave before the filter, and report what came back without a score.
fn finish_confidence(
    report: &mut Report,
    scores: &mut AssayScores<'_, impl FnMut(&str)>,
    filter: Option<ConfidenceFilter>,
    hidden: &BTreeSet<usize>,
    dropped: &BTreeSet<usize>,
) {
    report.warnings.append(&mut scores.warnings);

    if let Some(filter) = &filter {
        let minimum = filter.minimum;
        if !hidden.is_empty() {
            report.analysis.notes.push(format!(
                "{} row(s) are hidden because ChEMBL's lowest assay confidence for them is below {minimum} (--assay-confidence). Every row shown in their place was scored too.",
                hidden.len()
            ));
        }
        if !hidden.is_empty() || !dropped.is_empty() {
            let mut row = 0;
            report.analysis.groups.retain(|_| {
                let keep = !hidden.contains(&row) && !dropped.contains(&row);
                row += 1;
                keep
            });
        }
        // The notes were written before this filter, so the counts they give
        // are restated rather than left to disagree with the table.
        for counts in &filter.sections {
            let (section, before, after) = (counts.section, counts.n_rows, counts.n_kept);
            if before == after {
                continue;
            }
            let was = section_note(section, before);
            if after == 0 {
                report.analysis.notes.retain(|note| *note != was);
            } else if let Some(note) = report.analysis.notes.iter_mut().find(|note| **note == was) {
                *note = section_note(section, after);
            }
        }
    }

    report.confidence_filter = filter;

    // Only an answer from ChEMBL supports "ChEMBL gives no score"; an assay
    // that could not be looked up is counted apart.
    let (mut unanswered, mut unscored) = (0, 0);
    for group in &report.analysis.groups {
        let Some(confidence) = &group.confidence else {
            continue;
        };
        if scores.is_unanswered(group) {
            unanswered += 1;
        } else if confidence.lowest.is_none() {
            unscored += 1;
        }
    }
    if unanswered > 0 {
        report.analysis.notes.push(format!(
            "{unanswered} row(s) have assays whose confidence could not be looked up, so CONF is '?' or covers only part of the row. That is not a low score, and it does not hide a row."
        ));
    }
    if unscored > 0 {
        report.analysis.notes.push(format!(
            "{unscored} row(s) show '?' in CONF: their assays were looked up and ChEMBL gives no confidence score for them. That is not a low score, so such a row is never hidden."
        ));
    }
}

/// ChEMBL's assay confidence, from the cache first and then the network,
/// remembering what it has already asked about so no assay is fetched twice.
struct AssayScores<'a, F> {
    /// By assay ID: a row's scores are looked up by key, not by scanning
    /// every assay fetched so far.
    known: BTreeMap<String, AssayInfo>,
    /// Every assay asked about, including those ChEMBL gives no score for.
    looked_up: BTreeSet<String>,
    /// Assays asked about without an answer: offline, or a failed request.
    unanswered: BTreeSet<String>,
    client: Option<&'a mut ChemblClient>,
    cache: Option<&'a mut Cache>,
    warnings: Vec<String>,
    progress: F,
}

impl<F: FnMut(&str)> AssayScores<'_, F> {
    /// Whether every assay behind `group` has been looked up.
    fn is_resolved(&self, group: &ActivityGroup) -> bool {
        group.assay_ids.iter().all(|id| self.looked_up.contains(id))
    }

    /// Whether any assay behind `group` could not be looked up.
    fn is_unanswered(&self, group: &ActivityGroup) -> bool {
        group
            .assay_ids
            .iter()
            .any(|id| self.unanswered.contains(id))
    }

    /// Look up the assays not asked about yet.
    fn resolve(&mut self, ids: &[String]) {
        let wanted: Vec<String> = ids
            .iter()
            .filter(|id| !self.looked_up.contains(*id))
            .cloned()
            .collect();
        if wanted.is_empty() {
            return;
        }
        // Asked about now, whatever comes back: a second pass must not
        // request the same assays again.
        self.looked_up.extend(wanted.iter().cloned());

        if let Some(cache) = self.cache.as_deref() {
            match cache.get_assays(&wanted) {
                Ok(found) => self.remember(found),
                Err(error) => self
                    .warnings
                    .push(format!("Cached assay confidence unreadable: {error}")),
            }
        }
        let missing: Vec<String> = wanted
            .into_iter()
            .filter(|id| !self.known.contains_key(id))
            .collect();
        if missing.is_empty() {
            return;
        }

        let Some(client) = self.client.as_deref_mut() else {
            self.unanswered.extend(missing);
            let note = "ChEMBL's assay confidence is not cached and cannot be fetched offline; it is reported as not known.".to_string();
            if !self.warnings.contains(&note) {
                self.warnings.push(note);
            }
            return;
        };
        (self.progress)(&format!(
            "Looking up ChEMBL's confidence for {} assay(s)...",
            missing.len()
        ));
        match client.assays(&missing) {
            Ok(found) => {
                if let Some(cache) = self.cache.as_deref_mut()
                    && let Err(error) = cache.put_assays(&found)
                {
                    self.warnings
                        .push(format!("Assay confidence was not cached: {error}"));
                }
                self.remember(found);
            }
            Err(error) => {
                self.unanswered.extend(missing);
                let note = format!(
                    "ChEMBL's assay confidence could not be fetched ({error}); it is reported as not known."
                );
                if !self.warnings.contains(&note) {
                    self.warnings.push(note);
                }
            }
        }
    }

    /// Keep what came back, by assay ID.
    fn remember(&mut self, found: Vec<AssayInfo>) {
        self.known.extend(
            found
                .into_iter()
                .map(|assay| (assay.assay_chembl_id.clone(), assay)),
        );
    }

    /// What the scores say about one row.
    fn summarise(&self, group: &ActivityGroup) -> ConfidenceSummary {
        let score = |id: &String| -> Option<i64> {
            self.known.get(id).and_then(|assay| assay.confidence_score)
        };
        let scores: Vec<i64> = group.assay_ids.iter().filter_map(score).collect();
        let unknown = group.assay_ids.len() - scores.len();
        let mut summary = ConfidenceSummary::from_scores(&scores, unknown);
        // ChEMBL's wording for the lowest score, from this row's own assay:
        // another row's assay may share the score but not the reason.
        summary.lowest_description = summary.lowest.and_then(|lowest| {
            group
                .assay_ids
                .iter()
                .filter_map(|id| self.known.get(id))
                .find(|assay| assay.confidence_score == Some(lowest))
                .and_then(|assay| assay.confidence_description.clone())
        });
        summary
    }
}

/// The records of a cached fetch, what it retrieved, and where it is from.
type Read = (
    Vec<ActivityRecord>,
    FetchInfo,
    DataSource,
    i64,
    Option<String>,
);

fn from_cached_fetch(
    cached: CachedFetch,
    source: DataSource,
    query: &ActivityQuery,
    warnings: &mut Vec<String>,
) -> Read {
    let CachedFetch {
        type_set,
        stamp,
        records,
    } = cached;
    if type_set != type_set_key(query) {
        warnings.push(format!(
            "Cached records come from a wider fetch ({type_set}); the measurement types not asked for are filtered out below and counted."
        ));
    }
    let fetch = FetchInfo {
        total_count: stamp.total_count,
        retrieved: records.len(),
        truncated: !stamp.complete,
        skipped: Vec::new(),
    };
    (
        records,
        fetch,
        source,
        stamp.fetched_at,
        stamp.chembl_release,
    )
}

/// How many records were measured on another form of the compound, such as a
/// salt, and on which ones. The summaries pool all forms, so this is said.
fn form_warnings(chembl_id: &str, records: &[ActivityRecord]) -> Vec<String> {
    let mut forms: BTreeMap<&str, usize> = BTreeMap::new();
    for record in records {
        if record.molecule_chembl_id != chembl_id {
            *forms.entry(&record.molecule_chembl_id).or_default() += 1;
        }
    }
    let mut warnings = Vec::new();
    if let Some(unnamed) = forms.remove("") {
        warnings.push(format!(
            "{unnamed} record(s) do not say which form of the compound was tested."
        ));
    }
    if forms.is_empty() {
        return warnings;
    }
    let mut forms: Vec<(&str, usize)> = forms.into_iter().collect();
    forms.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(b.0)));
    let total: usize = forms.iter().map(|(_, n)| n).sum();
    let listed: Vec<String> = forms.iter().map(|(id, n)| format!("{id} ({n})")).collect();
    warnings.push(format!(
        "{total} of the {} record(s) read were measured on other forms of {chembl_id}, and are pooled with it: {}.",
        records.len(),
        listed.join(", ")
    ));
    warnings
}

struct Resolved {
    compound: Compound,
    other_matches: Vec<Compound>,
}

fn resolve_compound(
    query: &str,
    options: &RunOptions,
    client: Option<&mut ChemblClient>,
    cache: Option<&mut Cache>,
    warnings: &mut Vec<String>,
    progress: &mut impl FnMut(&str),
) -> Result<Resolved, AppError> {
    let mut client = client;

    // A ChEMBL ID needs no search.
    if looks_like_chembl_id(query) {
        let id = normalise_chembl_id(query)?;
        if let Some(cached) = cache
            .as_deref()
            .map(|c| c.get_compound(&id))
            .transpose()?
            .flatten()
            && (options.offline || (!options.refresh && cached.is_fresh(options.max_age)))
        {
            return Ok(Resolved {
                compound: cached.compound,
                other_matches: Vec::new(),
            });
        }
        if options.offline {
            return Err(AppError::OfflineMiss {
                query: query.to_string(),
            });
        }
        let client_ref = client.as_deref_mut().ok_or(AppError::OfflineMiss {
            query: query.to_string(),
        })?;
        progress(&format!("looking up {id}…"));
        let compound = match client_ref.molecule_by_id(&id) {
            Ok(Some(compound)) => compound,
            Ok(None) => return Err(AppError::CompoundNotFound(query.to_string())),
            Err(err) => {
                // The network is down: a cached copy of this compound is
                // better than no answer, as long as the user is told.
                let cached = cache
                    .as_deref()
                    .map(|c| c.get_compound(&id))
                    .transpose()?
                    .flatten();
                match (cached, err.is_retryable()) {
                    (Some(cached), true) => {
                        warnings.push(format!(
                            "ChEMBL could not be reached ({err}); {id} was read from the cache."
                        ));
                        return Ok(Resolved {
                            compound: cached.compound,
                            other_matches: Vec::new(),
                        });
                    }
                    _ => return Err(AppError::Api(err)),
                }
            }
        };
        if let Some(cache) = cache {
            warn_if_unsaved(cache.put_compound(&compound, None), &id, warnings);
        }
        return Ok(Resolved {
            compound,
            other_matches: Vec::new(),
        });
    }

    // A name: an earlier search for it says what it stands for. That a cached
    // compound has this name does not, since ChEMBL may know others that do;
    // it only answers when ChEMBL cannot be asked.
    if !options.refresh
        && let Some(cache) = cache.as_deref()
        && let Some(cached) = if options.offline {
            find_cached_name(cache, query)?
        } else {
            find_cached_search(cache, query)?
        }
        && (options.offline || cached.chosen.is_fresh(options.max_age))
    {
        return Ok(cached.resolve(query, warnings));
    }

    if options.offline {
        return Err(AppError::OfflineMiss {
            query: query.to_string(),
        });
    }

    let client_ref = client.ok_or(AppError::OfflineMiss {
        query: query.to_string(),
    })?;
    progress(&format!("searching ChEMBL for `{query}`…"));
    let mut matches = match client_ref.molecules_by_name(query, 25) {
        Ok(matches) => matches,
        Err(err) => {
            let cached = match cache.as_deref() {
                Some(cache) => find_cached_name(cache, query)?,
                None => None,
            };
            match (cached, err.is_retryable()) {
                (Some(cached), true) => {
                    warnings.push(format!(
                        "ChEMBL could not be reached ({err}); `{query}` was resolved from the cache."
                    ));
                    return Ok(cached.resolve(query, warnings));
                }
                _ => return Err(AppError::Api(err)),
            }
        }
    };
    if matches.is_empty() {
        return Err(AppError::CompoundNotFound(query.to_string()));
    }

    matches.sort_by_key(preference);
    let compound = matches.remove(0);
    warn_if_ambiguous(query, &compound, &matches, "ChEMBL", warnings);

    if let Some(cache) = cache {
        let saved = cache.put_search(query, &compound, &matches);
        warn_if_unsaved(saved, &compound.chembl_id, warnings);
    }

    Ok(Resolved {
        compound,
        other_matches: matches,
    })
}

/// Sorts the compounds a name matches: a parent before its salts, then the
/// lowest ChEMBL ID, so the choice does not depend on whatever order ChEMBL
/// or the cache used.
fn preference(compound: &Compound) -> (bool, u64) {
    let is_parent = compound
        .parent_chembl_id
        .as_deref()
        .is_none_or(|parent| parent == compound.chembl_id);
    (!is_parent, numeric_id(&compound.chembl_id))
}

fn warn_if_ambiguous(
    query: &str,
    chosen: &Compound,
    others: &[Compound],
    place: &str,
    warnings: &mut Vec<String>,
) {
    if !others.is_empty() {
        warnings.push(format!(
            "`{query}` matched {} compounds in {place}; showing {}. Pass a ChEMBL ID to choose another.",
            others.len() + 1,
            chosen.chembl_id
        ));
    }
}

/// What the cache knows about a name.
struct CachedName {
    chosen: CachedCompound,
    others: Vec<Compound>,
    /// Where the matches were counted, for the warning.
    place: &'static str,
}

impl CachedName {
    fn resolve(self, query: &str, warnings: &mut Vec<String>) -> Resolved {
        let compound = self.chosen.compound;
        warn_if_ambiguous(query, &compound, &self.others, self.place, warnings);
        Resolved {
            compound,
            other_matches: self.others,
        }
    }
}

/// What an earlier search for this name found.
fn find_cached_search(cache: &Cache, query: &str) -> Result<Option<CachedName>, CacheError> {
    let found = cache.find_search(query)?;
    Ok(found.map(|(chosen, others)| CachedName {
        chosen,
        others,
        place: "ChEMBL",
    }))
}

/// The cached compound a name stands for, either because it was searched
/// before or because it is ChEMBL's own preferred name.
fn find_cached_name(cache: &Cache, query: &str) -> Result<Option<CachedName>, CacheError> {
    if let Some(searched) = find_cached_search(cache, query)? {
        return Ok(Some(searched));
    }
    let mut found = cache.find_by_pref_name(query)?;
    if found.is_empty() {
        return Ok(None);
    }
    found.sort_by_key(|cached| preference(&cached.compound));
    let chosen = found.remove(0);
    Ok(Some(CachedName {
        chosen,
        others: found.into_iter().map(|cached| cached.compound).collect(),
        place: "the cache",
    }))
}

fn numeric_id(chembl_id: &str) -> u64 {
    chembl_id
        .trim_start_matches(|c: char| !c.is_ascii_digit())
        .parse()
        .unwrap_or(u64::MAX)
}

/// Reason codes for skipped rows, re-exported for the UI layer.
pub fn skip_reason_label(reason: SkipReason) -> &'static str {
    reason.as_str()
}

#[cfg(test)]
mod tests {
    fn kinds() -> crate::analysis::TargetKinds {
        crate::analysis::TargetKinds::default()
    }

    use super::*;
    use chembl_api::{AssayType, Relation, TargetRef};

    fn compound() -> Compound {
        let mut compound = Compound::new("CHEMBL941");
        compound.pref_name = Some("IMATINIB".to_string());
        compound.molecule_type = Some("Small molecule".to_string());
        compound.max_phase = Some(4.0);
        compound.parent_chembl_id = Some("CHEMBL941".to_string());
        compound
    }

    fn record(id: i64) -> ActivityRecord {
        let mut target = TargetRef::new("CHEMBL1862");
        target.pref_name = Some("ABL1".to_string());
        target.organism = Some("Homo sapiens".to_string());
        let mut record = ActivityRecord::new(id, "CHEMBL941", target, "IC50");
        record.assay_type = AssayType::Binding;
        record.relation = Relation::Exact;
        record.value = Some(40.0 + id as f64);
        record.units = Some("nM".to_string());
        record
    }

    /// Fill a cache as a successful online run would, then read it offline.
    #[test]
    fn offline_run_is_served_entirely_from_cache() {
        let mut cache = Cache::open_in_memory().expect("cache");
        let options = RunOptions {
            offline: true,
            ..RunOptions::default()
        };
        let query = ActivityQuery {
            standard_types: options.filters.activity_types.clone(),
            max_records: options.max_records,
        };

        cache
            .put_search("imatinib", &compound(), &[])
            .expect("compound");
        cache
            .put_activities(
                "CHEMBL941",
                &query,
                &[record(1), record(2), record(3)],
                Some(3),
                true,
                Some("ChEMBL_37"),
            )
            .expect("activities");

        let report = run_compound("imatinib", &options, None, Some(&mut cache), |_| {})
            .expect("offline report");

        assert_eq!(report.compound.chembl_id, "CHEMBL941");
        assert_eq!(report.provenance.source, DataSource::Cache);
        assert_eq!(
            report.provenance.chembl_release.as_deref(),
            Some("ChEMBL_37")
        );
        assert_eq!(report.fetch.retrieved, 3);
        assert_eq!(report.analysis.counts.kept, 3);
        assert_eq!(report.analysis.groups.len(), 1);
        assert_eq!(
            report.analysis.groups[0].summary.as_ref().map(|s| s.n),
            Some(3)
        );
    }

    #[test]
    fn an_offline_name_lookup_finds_a_compound_cached_by_id() {
        // An online run for CHEMBL941 must make `chembl imatinib --offline`
        // work: the name is ChEMBL's own pref_name, not a guess.
        let mut cache = Cache::open_in_memory().expect("cache");
        let options = RunOptions {
            offline: true,
            ..RunOptions::default()
        };
        let query = ActivityQuery {
            standard_types: options.filters.activity_types.clone(),
            max_records: options.max_records,
        };
        cache.put_compound(&compound(), None).expect("compound");
        cache
            .put_activities("CHEMBL941", &query, &[record(1)], Some(1), true, None)
            .expect("activities");

        let report = run_compound("Imatinib", &options, None, Some(&mut cache), |_| {})
            .expect("offline report");
        assert_eq!(report.compound.chembl_id, "CHEMBL941");
    }

    #[test]
    fn offline_without_a_cached_compound_is_an_error_not_an_empty_answer() {
        let mut cache = Cache::open_in_memory().expect("cache");
        let options = RunOptions {
            offline: true,
            ..RunOptions::default()
        };
        let err = run_compound("imatinib", &options, None, Some(&mut cache), |_| {})
            .expect_err("must not invent an answer");
        assert!(matches!(err, AppError::OfflineMiss { .. }), "got {err:?}");
    }

    #[test]
    fn offline_with_a_compound_but_no_activities_says_so() {
        let mut cache = Cache::open_in_memory().expect("cache");
        cache
            .put_search("imatinib", &compound(), &[])
            .expect("compound");
        let options = RunOptions {
            offline: true,
            ..RunOptions::default()
        };
        let err = run_compound("imatinib", &options, None, Some(&mut cache), |_| {})
            .expect_err("no activities cached");
        assert!(
            matches!(err, AppError::OfflineNoActivities { .. }),
            "got {err:?}"
        );
    }

    #[test]
    fn a_cached_fetch_for_other_types_is_not_reused() {
        let mut cache = Cache::open_in_memory().expect("cache");
        cache
            .put_search("imatinib", &compound(), &[])
            .expect("compound");
        let stored_query = ActivityQuery {
            standard_types: vec!["Ki".into()],
            max_records: 5_000,
        };
        cache
            .put_activities(
                "CHEMBL941",
                &stored_query,
                &[record(1)],
                Some(1),
                true,
                None,
            )
            .expect("activities");

        let options = RunOptions {
            offline: true,
            ..RunOptions::default()
        };
        let err = run_compound("imatinib", &options, None, Some(&mut cache), |_| {})
            .expect_err("different type set");
        assert!(
            matches!(err, AppError::OfflineNoActivities { .. }),
            "got {err:?}"
        );
    }

    #[test]
    fn filters_can_change_without_loading_again() {
        let mut cache = Cache::open_in_memory().expect("cache");
        let options = RunOptions {
            offline: true,
            ..RunOptions::default()
        };
        let query = ActivityQuery {
            standard_types: options.filters.activity_types.clone(),
            max_records: options.max_records,
        };
        let mut bound = record(2);
        bound.relation = Relation::Greater;
        cache.put_compound(&compound(), None).expect("compound");
        cache
            .put_activities(
                "CHEMBL941",
                &query,
                &[record(1), bound],
                Some(2),
                true,
                None,
            )
            .expect("activities");

        let loaded =
            load_compound("CHEMBL941", &options, None, Some(&mut cache), |_| {}).expect("loaded");
        drop(cache);

        let dropped = Filters {
            censored: crate::analysis::CensoredPolicy::Drop,
            ..Filters::default()
        };
        assert_eq!(
            analyse(&loaded.records, "CHEMBL941", &kinds(), &Filters::default())
                .counts
                .kept,
            2
        );
        assert_eq!(
            analyse(&loaded.records, "CHEMBL941", &kinds(), &dropped)
                .counts
                .kept,
            1
        );
        assert_eq!(loaded.into_report(&dropped).analysis.counts.kept, 1);
    }
}
