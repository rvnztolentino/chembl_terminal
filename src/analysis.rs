//! Filtering and summarising of activity records.
//!
//! The scientific rules this module enforces:
//!
//! * Records are grouped by target **and** mutant form **and** assay type
//!   **and** `standard_type` **and** units. A mutant can bind a thousand times
//!   more weakly than the usual protein, so the two never share a median. Ki,
//!   Kd, IC50 and EC50 are never pooled, and neither are binding and functional
//!   assays, or nM and µg/mL.
//! * A summary carries `n` and the spread it was computed from, always.
//! * Censored records (`>`, `<`, `>=`, `<=`) never enter a summary.
//! * Potential duplicates and records with a ChEMBL warning are counted, but
//!   left out of summaries unless asked for.
//! * Concentrations are summarised on a log scale, everything else on a linear
//!   one; see [`Scale`].
//! * Records without a value are counted, never interpolated.
//! * Every filter is explicit and reported, so nothing is dropped silently.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashSet};

use serde::Serialize;

use chembl_api::{ActivityRecord, AssayType, Relation, TargetRef, canonical_standard_type};

/// What to do with records whose relation is `>`/`<`/`>=`/`<=`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum CensoredPolicy {
    /// Keep them, count them, flag them — but never summarise them.
    Flag,
    /// Remove them from the analysis entirely.
    Drop,
    /// Show only censored records (useful for auditing a data set).
    Only,
}

impl CensoredPolicy {
    pub fn describe(self) -> &'static str {
        match self {
            Self::Flag => "kept and flagged, never summarised",
            Self::Drop => "dropped",
            Self::Only => "only censored records are shown",
        }
    }
}

/// The filters in force. Every one of these is shown to the user.
#[derive(Debug, Clone, Serialize)]
pub struct Filters {
    /// `standard_type` values kept. Empty = all. Matched as ChEMBL would match
    /// them, so the cache and the web services give the same answer.
    pub activity_types: Vec<String>,
    /// Assay types kept. Empty = all.
    pub assay_types: Vec<AssayType>,
    /// Target organism kept, compared case-insensitively. `None` = all.
    pub organism: Option<String>,
    pub censored: CensoredPolicy,
    /// Keep records carrying a ChEMBL `data_validity_comment` in summaries.
    pub include_validity_flagged: bool,
    /// Keep records ChEMBL marks `potential_duplicate` in summaries.
    pub include_potential_duplicates: bool,
}

impl Default for Filters {
    fn default() -> Self {
        Self {
            activity_types: vec![
                "Ki".to_string(),
                "Kd".to_string(),
                "IC50".to_string(),
                "EC50".to_string(),
            ],
            assay_types: Vec::new(),
            organism: None,
            censored: CensoredPolicy::Flag,
            include_validity_flagged: false,
            include_potential_duplicates: false,
        }
    }
}

impl Filters {
    pub(crate) fn keeps_activity_type(&self, standard_type: &str) -> bool {
        self.activity_types.is_empty()
            || self
                .activity_types
                .iter()
                .any(|t| canonical_standard_type(t) == standard_type)
    }

    fn keeps_assay_type(&self, assay_type: &AssayType) -> bool {
        self.assay_types.is_empty() || self.assay_types.contains(assay_type)
    }

    fn keeps_organism(&self, organism: Option<&str>) -> bool {
        match (&self.organism, organism) {
            (None, _) => true,
            (Some(_), None) => false,
            (Some(wanted), Some(actual)) => wanted.eq_ignore_ascii_case(actual),
        }
    }
}

/// How many records each filter removed. Shown so no exclusion is silent.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize)]
pub struct RecordCounts {
    pub fetched: usize,
    pub kept: usize,
    pub excluded_activity_type: usize,
    pub excluded_assay_type: usize,
    pub excluded_organism: usize,
    pub excluded_censored: usize,
    pub excluded_non_censored: usize,
}

/// The identity of a group of comparable measurements.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize)]
pub struct GroupKey {
    pub target: TargetRef,
    /// Mutant form of the target, as ChEMBL writes it, e.g. `T315I`. `None`
    /// means ChEMBL records no mutation, which is not proof of wild type.
    pub variant: Option<String>,
    pub assay_type: AssayType,
    pub standard_type: String,
    /// `None` means ChEMBL reported no units for these records.
    pub units: Option<String>,
}

/// What ChEMBL writes when an assay used a mutant but the source did not say
/// which. Such records may not all be the same mutant.
pub const UNSPECIFIED_VARIANT: &str = "UNDEFINED MUTATION";

impl GroupKey {
    /// Short name of the mutant form; `mutant?` when ChEMBL cannot name it.
    pub fn mutant_label(&self) -> Option<&str> {
        self.variant.as_deref().map(|variant| {
            if variant == UNSPECIFIED_VARIANT {
                "mutant?"
            } else {
                variant
            }
        })
    }

    /// True when the records may come from several different mutants.
    pub fn is_unspecified_mutant(&self) -> bool {
        self.variant.as_deref() == Some(UNSPECIFIED_VARIANT)
    }
}

/// The scale a median and its quartiles were calculated on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Scale {
    /// Halfway between 1 and 10000 is 100. Concentrations are compared by how
    /// many times larger one is than another.
    Log,
    /// Halfway between 1 and 9 is 5: percentages, values that already are
    /// logarithms (pIC50), and rows holding a zero or a negative value.
    Linear,
}

impl Scale {
    fn for_values(standard_type: &str, units: Option<&str>, values: &[f64]) -> Self {
        let concentration = CONCENTRATION_TYPES.contains(&standard_type) && units != Some("%");
        if concentration && values.iter().all(|&value| value > 0.0) {
            Self::Log
        } else {
            Self::Linear
        }
    }

    /// The point `weight` of the way from `low` to `high`.
    fn between(self, low: f64, high: f64, weight: f64) -> f64 {
        match self {
            // Kept between the two even if the ratio overflows.
            Self::Log => (low * (high / low).powf(weight)).max(low).min(high),
            Self::Linear => low * (1.0 - weight) + high * weight,
        }
    }
}

/// Measurement types that are concentrations, as ChEMBL spells them. A type
/// not listed here is summarised on a linear scale.
const CONCENTRATION_TYPES: [&str; 17] = [
    "Ki", "Kd", "Km", "IC50", "IC90", "EC50", "EC90", "AC50", "GI50", "CC50", "TC50", "LC50",
    "MIC", "MIC50", "MIC90", "MBC", "Potency",
];

/// Why a group has no summary.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum NoSummary {
    NoExactValues,
    OnlyDuplicates,
    OnlyFlagged,
    OnlyDuplicatesOrFlagged,
}

impl NoSummary {
    /// A few words, for a table cell.
    pub fn short(self) -> &'static str {
        match self {
            Self::NoExactValues => "no '=' values",
            Self::OnlyDuplicates => "only duplicates",
            Self::OnlyFlagged => "only flagged",
            Self::OnlyDuplicatesOrFlagged => "duplicates, flagged",
        }
    }

    pub fn describe(self) -> &'static str {
        match self {
            Self::NoExactValues => "there are no exact values",
            Self::OnlyDuplicates => "every exact value is a potential duplicate",
            Self::OnlyFlagged => "every exact value has a ChEMBL warning",
            Self::OnlyDuplicatesOrFlagged => {
                "every exact value is a potential duplicate or has a ChEMBL warning"
            }
        }
    }
}

/// A summary of the exact values in one group.
///
/// This is a summary of several independent experiments, not a measurement.
/// `n` and the spread travel with it so one point can never be mistaken for
/// forty.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ValueSummary {
    pub n: usize,
    /// The scale `median`, `q1` and `q3` were calculated on.
    pub scale: Scale,
    pub median: f64,
    pub q1: f64,
    pub q3: f64,
    pub min: f64,
    pub max: f64,
}

impl ValueSummary {
    /// Build a summary from exact values. `None` when there are none.
    pub fn from_values(values: &[f64], scale: Scale) -> Option<Self> {
        if values.is_empty() {
            return None;
        }
        let mut sorted: Vec<f64> = values.to_vec();
        sorted.sort_by(f64::total_cmp);
        Some(Self {
            n: sorted.len(),
            scale,
            median: quantile(&sorted, 0.5, scale),
            q1: quantile(&sorted, 0.25, scale),
            q3: quantile(&sorted, 0.75, scale),
            min: sorted[0],
            max: sorted[sorted.len() - 1],
        })
    }

    /// True when there is more than one point, i.e. when a spread exists.
    pub fn has_spread(&self) -> bool {
        self.n > 1
    }

    /// Ratio between the largest and smallest value, when both are positive.
    pub fn fold_range(&self) -> Option<f64> {
        if self.n > 1 && self.min > 0.0 {
            Some(self.max / self.min)
        } else {
            None
        }
    }
}

/// A censored record, kept visible rather than summarised.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CensoredValue {
    pub relation: Relation,
    pub value: Option<f64>,
}

/// One target / mutant / assay type / measurement type / units combination.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ActivityGroup {
    pub key: GroupKey,
    /// Summary of the exact values, or `None` when the group has none.
    pub summary: Option<ValueSummary>,
    /// Why there is no summary; `None` when there is one.
    pub no_summary_because: Option<NoSummary>,
    pub n_records: usize,
    pub n_exact: usize,
    pub n_censored: usize,
    pub n_unknown_relation: usize,
    pub n_missing_value: usize,
    /// Records carrying a ChEMBL curation warning.
    pub n_validity_flagged: usize,
    /// Records ChEMBL marks as a potential duplicate of another row.
    pub n_potential_duplicate: usize,
    /// Records measured on another form of the compound, such as a salt.
    pub n_other_form: usize,
    /// Whether flagged records were allowed into the summary.
    pub validity_flagged_in_summary: bool,
    /// Whether potential duplicates were allowed into the summary.
    pub potential_duplicates_in_summary: bool,
    pub censored_values: Vec<CensoredValue>,
    pub documents: usize,
    pub year_range: Option<(i64, i64)>,
    pub activity_ids: Vec<i64>,
}

impl ActivityGroup {
    /// A one-line statement of what to know about the records behind this
    /// group's summary, and what is missing from it.
    pub fn missing_note(&self) -> Option<String> {
        let mut parts = Vec::new();
        if self.n_censored > 0 {
            parts.push(format!("{} censored", self.n_censored));
        }
        if self.n_missing_value > 0 {
            parts.push(format!("{} with no value", self.n_missing_value));
        }
        if self.n_unknown_relation > 0 {
            parts.push(format!(
                "{} with no usable relation",
                self.n_unknown_relation
            ));
        }
        if self.n_validity_flagged > 0 {
            parts.push(format!(
                "{} ChEMBL-flagged{}",
                self.n_validity_flagged,
                if self.validity_flagged_in_summary {
                    " (in summary)"
                } else {
                    " (excluded)"
                }
            ));
        }
        if self.n_potential_duplicate > 0 {
            parts.push(format!(
                "{} potential duplicate{}{}",
                self.n_potential_duplicate,
                if self.n_potential_duplicate == 1 {
                    ""
                } else {
                    "s"
                },
                if self.potential_duplicates_in_summary {
                    " (in summary)"
                } else {
                    " (excluded)"
                }
            ));
        }
        if self.n_other_form > 0 {
            parts.push(format!("{} on another form", self.n_other_form));
        }
        if parts.is_empty() {
            None
        } else {
            Some(parts.join(", "))
        }
    }
}

/// The result of filtering and grouping a set of records.
#[derive(Debug, Clone, Serialize)]
pub struct Analysis {
    pub filters: Filters,
    pub counts: RecordCounts,
    pub groups: Vec<ActivityGroup>,
    /// Plain-language statements about what is not in the numbers.
    pub notes: Vec<String>,
}

impl Analysis {
    pub fn targets(&self) -> usize {
        let mut ids: Vec<&str> = self
            .groups
            .iter()
            .map(|g| g.key.target.chembl_id.as_str())
            .collect();
        ids.sort_unstable();
        ids.dedup();
        ids.len()
    }
}

/// The reason given for leaving out a potential duplicate.
pub(crate) const POTENTIAL_DUPLICATE: &str = "potential duplicate";

/// Why a record is left out of its group's summary, or `None` when it is in.
///
/// The summary itself is built with this function, so what a UI says about a
/// record cannot drift from what was calculated.
pub fn exclusion_reason(record: &ActivityRecord, filters: &Filters) -> Option<&'static str> {
    if record.value.is_none() {
        return Some("no value recorded");
    }
    match &record.relation {
        Relation::Exact => {}
        relation if relation.is_censored() => return Some("a bound, not an exact value"),
        Relation::Approximate => return Some("approximate value"),
        Relation::Unknown => return Some("no relation recorded"),
        _ => return Some("unrecognised relation"),
    }
    if record.data_validity_comment.is_some() && !filters.include_validity_flagged {
        return Some("ChEMBL data-validity warning");
    }
    if record.potential_duplicate && !filters.include_potential_duplicates {
        return Some(POTENTIAL_DUPLICATE);
    }
    None
}

/// A record behind a group, with its place in the summary.
pub struct GroupRecord<'a> {
    pub record: &'a ActivityRecord,
    /// Why it is left out of the summary; `None` when it is counted.
    pub excluded: Option<&'static str>,
}

/// The records behind `group`: those in its summary first, by value.
pub fn group_records<'a>(
    group: &ActivityGroup,
    records: &'a [ActivityRecord],
    filters: &Filters,
) -> Vec<GroupRecord<'a>> {
    let ids: HashSet<i64> = group.activity_ids.iter().copied().collect();
    let mut rows: Vec<GroupRecord<'a>> = records
        .iter()
        .filter(|record| ids.contains(&record.activity_id))
        .map(|record| GroupRecord {
            record,
            excluded: exclusion_reason(record, filters),
        })
        .collect();
    rows.sort_by(|a, b| {
        a.excluded
            .is_some()
            .cmp(&b.excluded.is_some())
            .then_with(|| compare_optional(a.record.value, b.record.value))
            .then_with(|| a.record.activity_id.cmp(&b.record.activity_id))
    });
    rows
}

/// Ascending, with missing values last.
pub(crate) fn compare_optional(a: Option<f64>, b: Option<f64>) -> Ordering {
    match (a, b) {
        (Some(x), Some(y)) => x.total_cmp(&y),
        (Some(_), None) => Ordering::Less,
        (None, Some(_)) => Ordering::Greater,
        (None, None) => Ordering::Equal,
    }
}

/// Apply `filters` to `records`, then group and summarise what is left.
///
/// `compound_id` is the compound being looked at; records measured on any
/// other form of it are pooled, and counted per group.
pub fn analyse(records: &[ActivityRecord], compound_id: &str, filters: &Filters) -> Analysis {
    let mut counts = RecordCounts {
        fetched: records.len(),
        ..RecordCounts::default()
    };

    let mut kept: Vec<&ActivityRecord> = Vec::with_capacity(records.len());
    for record in records {
        if !filters.keeps_activity_type(&record.standard_type) {
            counts.excluded_activity_type += 1;
            continue;
        }
        if !filters.keeps_assay_type(&record.assay_type) {
            counts.excluded_assay_type += 1;
            continue;
        }
        if !filters.keeps_organism(record.target.organism.as_deref()) {
            counts.excluded_organism += 1;
            continue;
        }
        match filters.censored {
            CensoredPolicy::Drop if record.relation.is_censored() => {
                counts.excluded_censored += 1;
                continue;
            }
            CensoredPolicy::Only if !record.relation.is_censored() => {
                counts.excluded_non_censored += 1;
                continue;
            }
            _ => {}
        }
        kept.push(record);
    }
    counts.kept = kept.len();

    let mut buckets: BTreeMap<GroupKey, Vec<&ActivityRecord>> = BTreeMap::new();
    for record in kept {
        let key = GroupKey {
            target: record.target.clone(),
            variant: record
                .assay_variant_mutation
                .as_deref()
                .map(str::trim)
                .filter(|variant| !variant.is_empty())
                .map(str::to_string),
            assay_type: record.assay_type.clone(),
            standard_type: record.standard_type.clone(),
            units: record.units.clone(),
        };
        buckets.entry(key).or_default().push(record);
    }

    let mut groups: Vec<ActivityGroup> = buckets
        .into_iter()
        .map(|(key, records)| build_group(key, &records, compound_id, filters))
        .collect();

    // Most-measured groups first; within equal n, the more potent median.
    groups.sort_by(|a, b| {
        // By the n on show, then the lowest median.
        let n = |g: &ActivityGroup| g.summary.as_ref().map_or(0, |s| s.n);
        let median = |g: &ActivityGroup| g.summary.as_ref().map(|s| s.median);
        n(b).cmp(&n(a))
            .then_with(|| compare_optional(median(a), median(b)))
            .then_with(|| a.key.cmp(&b.key))
    });

    let notes = build_notes(&counts, &groups, filters);

    Analysis {
        filters: filters.clone(),
        counts,
        groups,
        notes,
    }
}

fn build_group(
    key: GroupKey,
    records: &[&ActivityRecord],
    compound_id: &str,
    filters: &Filters,
) -> ActivityGroup {
    let mut exact_values: Vec<f64> = Vec::new();
    let mut censored_values: Vec<CensoredValue> = Vec::new();
    let mut documents: Vec<&str> = Vec::new();
    let mut activity_ids: Vec<i64> = Vec::with_capacity(records.len());
    let (mut n_exact, mut n_censored, mut n_unknown, mut n_missing) = (0, 0, 0, 0);
    let (mut n_flagged, mut n_duplicate, mut n_other_form) = (0, 0, 0);
    let (mut left_out_flagged, mut left_out_duplicate) = (false, false);
    let mut year_min: Option<i64> = None;
    let mut year_max: Option<i64> = None;

    for record in records {
        activity_ids.push(record.activity_id);
        if record.data_validity_comment.is_some() {
            n_flagged += 1;
        }
        if record.potential_duplicate {
            n_duplicate += 1;
        }
        // Blank means ChEMBL does not say, which is not another form.
        if !record.molecule_chembl_id.is_empty() && record.molecule_chembl_id != compound_id {
            n_other_form += 1;
        }
        if let Some(doc) = record.document_chembl_id.as_deref()
            && !documents.contains(&doc)
        {
            documents.push(doc);
        }
        if let Some(year) = record.document_year {
            year_min = Some(year_min.map_or(year, |y: i64| y.min(year)));
            year_max = Some(year_max.map_or(year, |y: i64| y.max(year)));
        }

        if record.value.is_none() {
            n_missing += 1;
            if record.relation.is_censored() {
                n_censored += 1;
                censored_values.push(CensoredValue {
                    relation: record.relation.clone(),
                    value: None,
                });
            }
            continue;
        }

        match &record.relation {
            Relation::Exact => {
                n_exact += 1;
                if exclusion_reason(record, filters).is_none() {
                    exact_values.extend(record.value);
                } else {
                    left_out_flagged |=
                        record.data_validity_comment.is_some() && !filters.include_validity_flagged;
                    left_out_duplicate |=
                        record.potential_duplicate && !filters.include_potential_duplicates;
                }
            }
            relation if relation.is_censored() => {
                n_censored += 1;
                censored_values.push(CensoredValue {
                    relation: relation.clone(),
                    value: record.value,
                });
            }
            Relation::Unknown => n_unknown += 1,
            // `~` and anything ChEMBL adds later: not an exact number either.
            _ => n_unknown += 1,
        }
    }

    censored_values.sort_by(|a, b| {
        a.relation
            .cmp(&b.relation)
            .then_with(|| compare_optional(a.value, b.value))
    });

    let scale = Scale::for_values(&key.standard_type, key.units.as_deref(), &exact_values);
    let summary = ValueSummary::from_values(&exact_values, scale);
    let no_summary_because = match (left_out_duplicate, left_out_flagged) {
        _ if summary.is_some() => None,
        (true, true) => Some(NoSummary::OnlyDuplicatesOrFlagged),
        (true, false) => Some(NoSummary::OnlyDuplicates),
        (false, true) => Some(NoSummary::OnlyFlagged),
        (false, false) => Some(NoSummary::NoExactValues),
    };

    ActivityGroup {
        key,
        summary,
        no_summary_because,
        n_records: records.len(),
        n_exact,
        n_censored,
        n_unknown_relation: n_unknown,
        n_missing_value: n_missing,
        n_validity_flagged: n_flagged,
        n_potential_duplicate: n_duplicate,
        n_other_form,
        validity_flagged_in_summary: filters.include_validity_flagged,
        potential_duplicates_in_summary: filters.include_potential_duplicates,
        censored_values,
        documents: documents.len(),
        year_range: match (year_min, year_max) {
            (Some(lo), Some(hi)) => Some((lo, hi)),
            _ => None,
        },
        activity_ids,
    }
}

fn build_notes(counts: &RecordCounts, groups: &[ActivityGroup], filters: &Filters) -> Vec<String> {
    let mut notes = Vec::new();

    if counts.fetched == 0 {
        notes.push(if filters.activity_types.is_empty() {
            "ChEMBL returned no activity records for this compound.".to_string()
        } else {
            // Only these types were asked for, so nothing is known about others.
            format!(
                "ChEMBL returned no {} records for this compound. It may have other measurement types (--activity-type all), and ChEMBL matches a type's spelling exactly, case included.",
                filters.activity_types.join(", ")
            )
        });
        return notes;
    }
    if counts.kept == 0 {
        notes.push("Every fetched record was removed by the filters above.".to_string());
    }

    let censored: usize = groups.iter().map(|g| g.n_censored).sum();
    if censored > 0 {
        notes.push(format!(
            "{censored} record(s) report a bound ('>' or '<'), not a measurement: {}.",
            filters.censored.describe()
        ));
    }

    let missing: usize = groups.iter().map(|g| g.n_missing_value).sum();
    if missing > 0 {
        notes.push(format!(
            "{missing} record(s) carry no numeric value in ChEMBL; they are counted, never estimated."
        ));
    }

    let unknown: usize = groups.iter().map(|g| g.n_unknown_relation).sum();
    if unknown > 0 {
        notes.push(format!(
            "{unknown} record(s) have no usable relation in ChEMBL and are left out of summaries."
        ));
    }

    let flagged: usize = groups.iter().map(|g| g.n_validity_flagged).sum();
    if flagged > 0 {
        notes.push(if filters.include_validity_flagged {
            format!("{flagged} record(s) carry a ChEMBL data-validity warning and ARE included in the summaries (--include-flagged).")
        } else {
            format!("{flagged} record(s) carry a ChEMBL data-validity warning and are excluded from the summaries (--include-flagged to include).")
        });
    }

    let duplicates: usize = groups.iter().map(|g| g.n_potential_duplicate).sum();
    if duplicates > 0 {
        notes.push(if filters.include_potential_duplicates {
            format!("{duplicates} record(s) are marked potential duplicates by ChEMBL and ARE included in the summaries (--include-duplicates).")
        } else {
            format!("{duplicates} record(s) are marked potential duplicates by ChEMBL and are excluded from the summaries (--include-duplicates to include).")
        });
    }

    let on_scale = |scale: Scale| {
        groups
            .iter()
            .filter_map(|g| g.summary.as_ref())
            .filter(|s| s.has_spread() && s.scale == scale)
            .count()
    };
    if on_scale(Scale::Log) > 0 {
        notes.push(
            "Medians and quartiles of concentrations (Ki, Kd, IC50, EC50, Potency and similar) are calculated on a log scale: halfway between 1 and 10000 is 100."
                .to_string(),
        );
    }
    let linear = on_scale(Scale::Linear);
    if linear > 0 {
        notes.push(format!(
            "{linear} row(s) are summarised on a linear scale, because their values are not a known concentration type or include a zero or negative."
        ));
    }

    let on_mutants = |unspecified_only: bool| -> usize {
        groups
            .iter()
            .filter(|g| g.key.variant.is_some())
            .filter(|g| !unspecified_only || g.key.is_unspecified_mutant())
            .map(|g| g.n_records)
            .sum()
    };
    let (mutants, unspecified) = (on_mutants(false), on_mutants(true));
    if mutants > 0 {
        notes.push(format!(
            "{mutants} record(s) tested a mutant form of the target; each mutant has its own row, named in brackets after the target."
        ));
    }
    if unspecified > 0 {
        notes.push(format!(
            "{unspecified} of those do not say which mutant was used; rows marked (mutant?) may mix different ones."
        ));
    }

    let singletons = groups
        .iter()
        .filter(|g| g.summary.as_ref().is_some_and(|s| s.n == 1))
        .count();
    if singletons > 0 {
        notes.push(format!(
            "{singletons} group(s) are summarised from a single measurement; n is shown for every row."
        ));
    }

    notes
}

/// Linear-interpolation quantile (the "type 7" definition used by R and
/// NumPy) over an already sorted slice, interpolating on `scale`.
fn quantile(sorted: &[f64], q: f64, scale: Scale) -> f64 {
    debug_assert!(!sorted.is_empty());
    if sorted.len() == 1 {
        return sorted[0];
    }
    let pos = (sorted.len() - 1) as f64 * q.clamp(0.0, 1.0);
    let lower = pos.floor() as usize;
    let upper = pos.ceil() as usize;
    if lower == upper {
        return sorted[lower];
    }
    let weight = pos - lower as f64;
    scale.between(sorted[lower], sorted[upper], weight)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn no_records_of_some_types_is_not_reported_as_no_records_at_all() {
        let limited = Filters {
            activity_types: vec!["ratio".to_string()],
            ..Filters::default()
        };
        let notes = analyse(&[], "CHEMBL941", &limited).notes.join("\n");
        assert!(
            notes.contains("no ratio records") && notes.contains("--activity-type"),
            "{notes}"
        );

        let all = Filters {
            activity_types: Vec::new(),
            ..Filters::default()
        };
        assert_eq!(
            analyse(&[], "CHEMBL941", &all).notes,
            ["ChEMBL returned no activity records for this compound."]
        );
    }
    use chembl_api::TargetRef;

    fn record(
        id: i64,
        target: &str,
        assay: &str,
        standard_type: &str,
        relation: &str,
        value: Option<f64>,
    ) -> ActivityRecord {
        ActivityRecord {
            activity_id: id,
            molecule_chembl_id: "CHEMBL941".to_string(),
            parent_molecule_chembl_id: None,
            assay_chembl_id: Some("CHEMBL1".to_string()),
            assay_type: AssayType::from_code(assay),
            assay_variant_mutation: None,
            assay_variant_accession: None,
            target: TargetRef {
                chembl_id: target.to_string(),
                pref_name: Some(target.to_string()),
                organism: Some("Homo sapiens".to_string()),
            },
            standard_type: standard_type.to_string(),
            relation: Relation::parse(Some(relation)),
            value,
            units: Some("nM".to_string()),
            upper_value: None,
            text_value: None,
            pchembl_value: None,
            data_validity_comment: None,
            potential_duplicate: false,
            activity_comment: None,
            document_chembl_id: Some(format!("DOC{id}")),
            document_year: Some(2003),
        }
    }

    #[test]
    fn quantiles_match_the_type_7_definition() {
        assert_eq!(quantile(&[1.0], 0.5, Scale::Linear), 1.0);
        assert_eq!(quantile(&[1.0, 3.0], 0.5, Scale::Linear), 2.0);
        assert_eq!(quantile(&[1.0, 2.0, 3.0], 0.5, Scale::Linear), 2.0);
        assert_eq!(quantile(&[1.0, 2.0, 3.0, 4.0], 0.25, Scale::Linear), 1.75);
        assert_eq!(quantile(&[1.0, 2.0, 3.0, 4.0], 0.75, Scale::Linear), 3.25);
        assert_eq!(quantile(&[1.0, 2.0, 3.0, 4.0], 0.5, Scale::Linear), 2.5);
    }

    #[test]
    fn mutant_forms_are_never_pooled() {
        let mutant = |id, variant: &str, value| ActivityRecord {
            assay_variant_mutation: Some(variant.to_string()),
            assay_variant_accession: Some("P00519".to_string()),
            ..record(id, "CHEMBL1862", "B", "Kd", "=", Some(value))
        };
        let records = vec![
            record(1, "CHEMBL1862", "B", "Kd", "=", Some(2.0)),
            record(2, "CHEMBL1862", "B", "Kd", "=", Some(4.0)),
            mutant(3, "T315I", 6000.0),
            mutant(4, "T315I", 8000.0),
            mutant(5, "Q252H", 24.0),
            // Blank is no mutant recorded, not a mutant without a name.
            mutant(6, " ", 3.0),
            mutant(7, "UNDEFINED MUTATION", 50.0),
        ];
        let analysis = analyse(&records, "CHEMBL941", &Filters::default());
        let median = |variant: Option<&str>| {
            analysis
                .groups
                .iter()
                .find(|g| g.key.variant.as_deref() == variant)
                .and_then(|g| g.summary.as_ref())
                .map(|s| (s.n, s.median))
        };
        assert_eq!(analysis.groups.len(), 4);
        assert_eq!(median(None), Some((3, 3.0)));
        // Halfway on a log scale: the square root of 6000 x 8000.
        let (n, t315i) = median(Some("T315I")).expect("T315I");
        assert_eq!((n, t315i.round()), (2, 6928.0));
        assert_eq!(median(Some("Q252H")), Some((1, 24.0)));
        assert_eq!(analysis.targets(), 1, "mutants are not extra targets");
        assert!(
            analysis.notes.iter().any(|n| n.contains("(mutant?)")),
            "{:?}",
            analysis.notes
        );
    }

    #[test]
    fn assay_types_are_never_pooled() {
        let records = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            record(2, "CHEMBL1862", "F", "IC50", "=", Some(1000.0)),
        ];
        let analysis = analyse(&records, "CHEMBL941", &Filters::default());
        assert_eq!(
            analysis.groups.len(),
            2,
            "binding and functional must split"
        );
        for group in &analysis.groups {
            assert_eq!(group.n_exact, 1);
        }
    }

    #[test]
    fn measurement_types_are_never_pooled() {
        let records = vec![
            record(1, "CHEMBL1862", "B", "Ki", "=", Some(10.0)),
            record(2, "CHEMBL1862", "B", "Kd", "=", Some(20.0)),
            record(3, "CHEMBL1862", "B", "IC50", "=", Some(30.0)),
            record(4, "CHEMBL1862", "B", "EC50", "=", Some(40.0)),
        ];
        let analysis = analyse(&records, "CHEMBL941", &Filters::default());
        assert_eq!(analysis.groups.len(), 4);
        let types: Vec<&str> = analysis
            .groups
            .iter()
            .map(|g| g.key.standard_type.as_str())
            .collect();
        for wanted in ["Ki", "Kd", "IC50", "EC50"] {
            assert!(types.contains(&wanted), "{wanted} must have its own group");
        }
    }

    #[test]
    fn units_are_never_mixed() {
        let mut other = record(2, "CHEMBL1862", "B", "IC50", "=", Some(0.5));
        other.units = Some("ug.mL-1".to_string());
        let records = vec![record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)), other];
        let analysis = analyse(&records, "CHEMBL941", &Filters::default());
        assert_eq!(analysis.groups.len(), 2, "nM and ug/mL must not be pooled");
    }

    #[test]
    fn a_group_names_its_type_as_chembl_spells_it() {
        let records = vec![
            record(1, "CHEMBL1862", "B", "Ki", "=", Some(10.0)),
            record(2, "CHEMBL1862", "B", "Residual activity", "=", Some(10.0)),
        ];
        let all = Filters {
            activity_types: Vec::new(),
            ..Filters::default()
        };
        let mut types: Vec<String> = analyse(&records, "CHEMBL941", &all)
            .groups
            .into_iter()
            .map(|group| group.key.standard_type)
            .collect();
        types.sort();
        assert_eq!(types, ["Ki", "Residual activity"]);
    }

    #[test]
    fn censored_records_never_enter_a_summary() {
        let records = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            record(2, "CHEMBL1862", "B", "IC50", ">", Some(10_000.0)),
            record(3, "CHEMBL1862", "B", "IC50", "<", Some(1.0)),
            record(4, "CHEMBL1862", "B", "IC50", ">=", Some(50_000.0)),
        ];
        let analysis = analyse(&records, "CHEMBL941", &Filters::default());
        let group = &analysis.groups[0];
        assert_eq!(group.n_records, 4);
        assert_eq!(group.n_exact, 1);
        assert_eq!(group.n_censored, 3);
        let summary = group.summary.as_ref().expect("one exact value");
        assert_eq!(summary.n, 1);
        assert_eq!(summary.median, 10.0);
        assert_eq!(group.censored_values.len(), 3);
    }

    #[test]
    fn censored_policy_drop_and_only() {
        let records = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            record(2, "CHEMBL1862", "B", "IC50", ">", Some(10_000.0)),
        ];
        let dropped = analyse(
            &records,
            "CHEMBL941",
            &Filters {
                censored: CensoredPolicy::Drop,
                ..Filters::default()
            },
        );
        assert_eq!(dropped.counts.excluded_censored, 1);
        assert_eq!(dropped.groups[0].n_records, 1);
        assert_eq!(dropped.groups[0].n_censored, 0);

        let only = analyse(
            &records,
            "CHEMBL941",
            &Filters {
                censored: CensoredPolicy::Only,
                ..Filters::default()
            },
        );
        assert_eq!(only.counts.excluded_non_censored, 1);
        assert_eq!(only.groups[0].n_censored, 1);
        assert!(only.groups[0].summary.is_none());
    }

    #[test]
    fn missing_values_are_counted_not_interpolated() {
        let records = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            record(2, "CHEMBL1862", "B", "IC50", "=", None),
            record(3, "CHEMBL1862", "B", "IC50", "", None),
        ];
        let analysis = analyse(&records, "CHEMBL941", &Filters::default());
        let group = &analysis.groups[0];
        assert_eq!(group.n_missing_value, 2);
        assert_eq!(group.summary.as_ref().map(|s| s.n), Some(1));
        assert!(
            analysis
                .notes
                .iter()
                .any(|n| n.contains("no numeric value")),
            "missing data must be stated: {:?}",
            analysis.notes
        );
    }

    #[test]
    fn n_and_spread_travel_with_every_summary() {
        let mut records = Vec::new();
        for (i, value) in [1.0, 2.0, 3.0, 4.0, 100.0].iter().enumerate() {
            records.push(record(
                i as i64 + 1,
                "CHEMBL1862",
                "B",
                "Ki",
                "=",
                Some(*value),
            ));
        }
        records.push(record(99, "CHEMBL2", "B", "Ki", "=", Some(7.0)));

        let analysis = analyse(&records, "CHEMBL941", &Filters::default());
        let many = analysis
            .groups
            .iter()
            .find(|g| g.key.target.chembl_id == "CHEMBL1862")
            .expect("group");
        let one = analysis
            .groups
            .iter()
            .find(|g| g.key.target.chembl_id == "CHEMBL2")
            .expect("group");

        let many_summary = many.summary.as_ref().expect("summary");
        assert_eq!(many_summary.n, 5);
        assert_eq!(many_summary.median, 3.0);
        assert_eq!(many_summary.min, 1.0);
        assert_eq!(many_summary.max, 100.0);
        assert!(many_summary.has_spread());

        let one_summary = one.summary.as_ref().expect("summary");
        assert_eq!(one_summary.n, 1);
        assert!(!one_summary.has_spread(), "n=1 must not look like a spread");
        assert_eq!(one_summary.fold_range(), None);
    }

    #[test]
    fn validity_flagged_records_are_excluded_by_default_and_counted() {
        let mut flagged = record(2, "CHEMBL1862", "B", "IC50", "=", Some(1_000_000.0));
        flagged.data_validity_comment = Some("Outside typical range".to_string());
        let records = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            flagged,
        ];

        let default = analyse(&records, "CHEMBL941", &Filters::default());
        let group = &default.groups[0];
        assert_eq!(group.n_exact, 2, "the record is still counted");
        assert_eq!(group.n_validity_flagged, 1);
        assert_eq!(group.summary.as_ref().map(|s| s.n), Some(1));

        let included = analyse(
            &records,
            "CHEMBL941",
            &Filters {
                include_validity_flagged: true,
                ..Filters::default()
            },
        );
        assert_eq!(included.groups[0].summary.as_ref().map(|s| s.n), Some(2));
    }

    #[test]
    fn potential_duplicates_are_left_out_by_default_and_counted() {
        let duplicate = ActivityRecord {
            potential_duplicate: true,
            ..record(2, "CHEMBL1862", "B", "Ki", "=", Some(1_000.0))
        };
        let records = vec![
            record(1, "CHEMBL1862", "B", "Ki", "=", Some(10.0)),
            duplicate,
        ];
        let default = analyse(&records, "CHEMBL941", &Filters::default());
        let group = &default.groups[0];
        assert_eq!((group.n_records, group.n_potential_duplicate), (2, 1));
        assert_eq!(default.counts.kept, 2, "it is still on show");
        assert_eq!(
            group.summary.as_ref().map(|s| (s.n, s.median)),
            Some((1, 10.0))
        );
        let notes = default.notes.join("\n");
        assert!(notes.contains("--include-duplicates"), "{notes}");

        let included = Filters {
            include_potential_duplicates: true,
            ..Filters::default()
        };
        assert_eq!(exclusion_reason(&records[1], &included), None);
        let included = analyse(&records, "CHEMBL941", &included);
        assert_eq!(included.groups[0].summary.as_ref().map(|s| s.n), Some(2));
    }

    #[test]
    fn a_row_without_a_median_says_why() {
        let duplicate = |id| ActivityRecord {
            potential_duplicate: true,
            ..record(id, "CHEMBL1862", "B", "Ki", "=", Some(10.0))
        };
        let flagged = |id| ActivityRecord {
            data_validity_comment: Some("Outside typical range".to_string()),
            ..record(id, "CHEMBL1862", "B", "Ki", "=", Some(10.0))
        };
        let bound = || record(9, "CHEMBL1862", "B", "Ki", ">", Some(10.0));
        for (records, why) in [
            (vec![duplicate(1), bound()], NoSummary::OnlyDuplicates),
            (vec![flagged(1), bound()], NoSummary::OnlyFlagged),
            (
                vec![duplicate(1), flagged(2)],
                NoSummary::OnlyDuplicatesOrFlagged,
            ),
            (vec![bound()], NoSummary::NoExactValues),
        ] {
            let analysis = analyse(&records, "CHEMBL941", &Filters::default());
            let group = &analysis.groups[0];
            assert!(group.summary.is_none());
            assert_eq!(group.no_summary_because, Some(why));
        }
        let analysis = analyse(
            &[record(1, "CHEMBL1862", "B", "Ki", "=", Some(10.0))],
            "CHEMBL941",
            &Filters::default(),
        );
        assert_eq!(analysis.groups[0].no_summary_because, None);
    }

    fn summary_of(standard_type: &str, units: Option<&str>, values: &[f64]) -> ValueSummary {
        let records: Vec<ActivityRecord> = values
            .iter()
            .zip(1..)
            .map(|(value, id)| ActivityRecord {
                units: units.map(str::to_string),
                ..record(id, "CHEMBL1862", "B", standard_type, "=", Some(*value))
            })
            .collect();
        let all = Filters {
            activity_types: Vec::new(),
            ..Filters::default()
        };
        let analysis = analyse(&records, "CHEMBL941", &all);
        analysis.groups[0].summary.clone().expect("summary")
    }

    #[test]
    fn concentrations_are_summarised_on_a_log_scale() {
        for kind in ["Ki", "Kd", "IC50", "EC50", "Potency", "MIC", "GI50"] {
            let summary = summary_of(kind, Some("nM"), &[10_000.0, 1.0]);
            assert_eq!(summary.scale, Scale::Log, "{kind}");
            let near = |value: f64, wanted: f64| (value / wanted - 1.0).abs() < 1e-12;
            assert!(near(summary.median, 100.0), "{kind}: {summary:?}");
            assert!(near(summary.q1, 10.0) && near(summary.q3, 1_000.0));
            assert_eq!((summary.min, summary.max), (1.0, 10_000.0));
        }
        // Values that are measurements themselves come back unchanged.
        let odd = summary_of("Ki", Some("nM"), &[3.0, 0.1, 700.0]);
        assert_eq!(odd.median, 3.0);
    }

    #[test]
    fn everything_else_is_summarised_on_a_linear_scale() {
        for (kind, units, values, median) in [
            ("Inhibition", Some("%"), [10.0, 90.0], 50.0),
            ("IC50", Some("%"), [10.0, 90.0], 50.0),
            ("pIC50", None, [5.0, 9.0], 7.0),
            ("Log IC50", None, [2.0, 4.0], 3.0),
            ("Ki", Some("nM"), [0.0, 10.0], 5.0),
            ("Ki", Some("nM"), [-10.0, 20.0], 5.0),
        ] {
            let summary = summary_of(kind, units, &values);
            assert_eq!(summary.scale, Scale::Linear, "{kind} {values:?}");
            assert_eq!(summary.median, median, "{kind} {values:?}");
        }
    }

    #[test]
    fn the_scale_is_stated_in_the_notes() {
        let notes = |values: [f64; 2]| {
            let records = [1, 2].map(|id| {
                record(
                    id,
                    "CHEMBL1862",
                    "B",
                    "Ki",
                    "=",
                    Some(values[id as usize - 1]),
                )
            });
            analyse(&records, "CHEMBL941", &Filters::default())
                .notes
                .join("\n")
        };
        assert!(notes([1.0, 2.0]).contains("log scale"));
        let linear = notes([0.0, 2.0]);
        assert!(
            linear.contains("linear scale") && !linear.contains("log scale"),
            "{linear}"
        );
    }

    #[test]
    fn records_of_another_form_are_counted_per_row() {
        let form = |id, molecule: &str| ActivityRecord {
            molecule_chembl_id: molecule.to_string(),
            ..record(id, "CHEMBL1862", "B", "Ki", "=", Some(10.0))
        };
        // The blank one does not say which form it was, so it is not claimed.
        let records = vec![form(1, "CHEMBL941"), form(2, "CHEMBL1642"), form(3, "")];
        let count = |compound: &str| {
            analyse(&records, compound, &Filters::default()).groups[0].n_other_form
        };
        assert_eq!(count("CHEMBL941"), 1);
        assert_eq!(count("CHEMBL1642"), 1);
    }

    #[test]
    fn rows_are_sorted_by_the_n_they_show() {
        let duplicate = |id| ActivityRecord {
            potential_duplicate: true,
            ..record(id, "CHEMBL1", "B", "Ki", "=", Some(5.0))
        };
        let records = [
            // Three exact values, but only one of them is in the median.
            duplicate(1),
            duplicate(2),
            record(3, "CHEMBL1", "B", "Ki", "=", Some(5.0)),
            record(4, "CHEMBL2", "B", "Ki", "=", Some(50.0)),
            record(5, "CHEMBL2", "B", "Ki", "=", Some(60.0)),
        ];
        let analysis = analyse(&records, "CHEMBL941", &Filters::default());
        let shown: Vec<usize> = analysis
            .groups
            .iter()
            .map(|g| g.summary.as_ref().map_or(0, |s| s.n))
            .collect();
        assert_eq!(shown, [2, 1]);
    }

    #[test]
    fn filters_report_what_they_removed() {
        let mut other_organism = record(2, "CHEMBL2", "B", "IC50", "=", Some(20.0));
        other_organism.target.organism = Some("Rattus norvegicus".to_string());
        let mut no_organism = record(3, "CHEMBL3", "B", "IC50", "=", Some(30.0));
        no_organism.target.organism = None;
        let records = vec![
            record(1, "CHEMBL1", "B", "IC50", "=", Some(10.0)),
            other_organism,
            no_organism,
            record(4, "CHEMBL4", "F", "IC50", "=", Some(40.0)),
            record(5, "CHEMBL5", "B", "Potency", "=", Some(50.0)),
        ];
        let analysis = analyse(
            &records,
            "CHEMBL941",
            &Filters {
                organism: Some("homo sapiens".to_string()),
                assay_types: vec![AssayType::Binding],
                ..Filters::default()
            },
        );
        assert_eq!(analysis.counts.fetched, 5);
        assert_eq!(analysis.counts.excluded_activity_type, 1);
        assert_eq!(analysis.counts.excluded_assay_type, 1);
        assert_eq!(analysis.counts.excluded_organism, 2);
        assert_eq!(analysis.counts.kept, 1);
    }
}
