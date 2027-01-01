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
//! * Rows are grouped into sections by ChEMBL's `target_type`, because a
//!   number measured against one protein and a readout on whole cells are not
//!   the same kind of evidence; see [`Section`].
//! * A record ChEMBL reports as inactive is counted as a result, not as a
//!   missing value.
//! * A median resting on a minority of a row's records, or spanning more than
//!   [`WIDE_SPREAD`]-fold, is marked rather than presented as a central value.
//! * Every filter is explicit and reported, so nothing is dropped silently.

use std::cmp::{Ordering, Reverse};
use std::collections::{BTreeMap, HashSet};

use serde::Serialize;

use chembl_api::{
    ActivityRecord, AssayType, Relation, TargetRef, canonical_standard_type, is_known_standard_type,
};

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

    /// True when the values are per concentration, as an association constant
    /// is: a larger one usually means tighter binding, the opposite of a Ki,
    /// Kd or IC50 in nM.
    pub fn is_reciprocal(&self) -> bool {
        self.units.as_deref().is_some_and(is_per_molar)
    }

    /// True when the records may come from several different mutants.
    pub fn is_unspecified_mutant(&self) -> bool {
        self.variant.as_deref() == Some(UNSPECIFIED_VARIANT)
    }
}

/// Whether a unit is one over a molar concentration, however it is written:
/// `M-1`, `uM-1`, `1/M`, or `10'5/M` with ChEMBL's power of ten in front.
///
/// A rate is not (`s-1`, `M-1 s-1`), and neither is a concentration whose
/// denominator is a volume (`ug.mL-1`) or a count per length (`mm-1`).
fn is_per_molar(unit: &str) -> bool {
    let mut unit = unit.trim();
    if let Some(power) = unit
        .strip_prefix("10'")
        .or_else(|| unit.strip_prefix("10^"))
    {
        unit = power
            .trim_start_matches('-')
            .trim_start_matches(|c: char| c.is_ascii_digit())
            .trim_start();
    }
    let base = unit
        .strip_prefix("1/")
        .or_else(|| unit.strip_prefix('/'))
        .or_else(|| unit.strip_suffix("^-1"))
        .or_else(|| unit.strip_suffix("^(-1)"))
        .or_else(|| unit.strip_suffix("-1"))
        .or_else(|| unit.strip_suffix("⁻¹"));
    // Case matters: M is molar, m is a metre or the prefix milli.
    base.and_then(|base| base.trim().strip_suffix('M'))
        .is_some_and(|prefix| matches!(prefix, "" | "m" | "u" | "µ" | "μ" | "n" | "p" | "f"))
}

/// What ChEMBL's `target_type` says about the kind of evidence a row holds.
///
/// ChEMBL calls everything an activity was recorded against a "target",
/// including cell lines, whole organisms and rows it has not checked. Only a
/// single protein or a defined complex supports a statement about potency at
/// a named protein: a group of complexes does not say which one was assayed,
/// and DNA, a lipid or a metal is a molecular target but not a protein.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
#[non_exhaustive]
pub enum TargetKind {
    SingleProtein,
    ProteinComplex,
    ChimericProtein,
    ProteinFamily,
    /// Several complexes, where the record does not say which was assayed.
    ProteinComplexGroup,
    NucleicAcid,
    /// Protein and nucleic acid together, such as a ribosome.
    ProteinNucleicAcidComplex,
    SmallMolecule,
    Oligosaccharide,
    Macromolecule,
    Lipid,
    Metal,
    CellLine,
    Organism,
    Tissue,
    Subcellular,
    /// An effect rather than a thing, such as hepatotoxicity.
    Phenotype,
    Admet,
    Unchecked,
    NonMolecular,
    /// ChEMBL's own `UNKNOWN`: it was looked up, and ChEMBL says the target is
    /// not identified. Not the same fact as [`TargetKind::Unknown`].
    UnknownToChembl,
    /// A `target_type` this tool does not recognise, kept as ChEMBL wrote it.
    Other(String),
    /// Not looked up, or ChEMBL reported none.
    Unknown,
}

impl TargetKind {
    /// Read ChEMBL's own `target_type` string.
    pub fn parse(raw: Option<&str>) -> Self {
        let Some(raw) = raw.map(str::trim).filter(|raw| !raw.is_empty()) else {
            return Self::Unknown;
        };
        match raw.to_ascii_uppercase().as_str() {
            "SINGLE PROTEIN" => Self::SingleProtein,
            "PROTEIN COMPLEX" => Self::ProteinComplex,
            "CHIMERIC PROTEIN" => Self::ChimericProtein,
            "PROTEIN FAMILY" | "PROTEIN-PROTEIN INTERACTION" | "SELECTIVITY GROUP" => {
                Self::ProteinFamily
            }
            "PROTEIN COMPLEX GROUP" => Self::ProteinComplexGroup,
            "NUCLEIC-ACID" => Self::NucleicAcid,
            "PROTEIN NUCLEIC-ACID COMPLEX" => Self::ProteinNucleicAcidComplex,
            "SMALL MOLECULE" => Self::SmallMolecule,
            "OLIGOSACCHARIDE" => Self::Oligosaccharide,
            "MACROMOLECULE" => Self::Macromolecule,
            "LIPID" => Self::Lipid,
            "METAL" => Self::Metal,
            "CELL-LINE" => Self::CellLine,
            "ORGANISM" => Self::Organism,
            "TISSUE" => Self::Tissue,
            "SUBCELLULAR" => Self::Subcellular,
            "PHENOTYPE" => Self::Phenotype,
            "ADMET" => Self::Admet,
            "UNCHECKED" => Self::Unchecked,
            "NON-MOLECULAR" | "NO TARGET" | "UNDEFINED" => Self::NonMolecular,
            "UNKNOWN" => Self::UnknownToChembl,
            _ => Self::Other(raw.to_string()),
        }
    }

    /// Which part of the table this row belongs in.
    pub fn section(&self) -> Section {
        match self {
            Self::SingleProtein | Self::ProteinComplex => Section::Proteins,
            Self::ChimericProtein => Section::Chimeric,
            Self::ProteinFamily | Self::ProteinComplexGroup => Section::Families,
            Self::NucleicAcid
            | Self::ProteinNucleicAcidComplex
            | Self::SmallMolecule
            | Self::Oligosaccharide
            | Self::Macromolecule
            | Self::Lipid
            | Self::Metal => Section::Molecules,
            Self::CellLine
            | Self::Organism
            | Self::Tissue
            | Self::Subcellular
            | Self::Phenotype => Section::Phenotypic,
            Self::Admet | Self::Unchecked | Self::NonMolecular | Self::UnknownToChembl => {
                Section::Unverified
            }
            Self::Other(_) | Self::Unknown => Section::UnknownType,
        }
    }

    /// ChEMBL's wording, in lower case.
    pub fn label(&self) -> &str {
        match self {
            Self::SingleProtein => "single protein",
            Self::ProteinComplex => "protein complex",
            Self::ChimericProtein => "chimeric protein",
            Self::ProteinFamily => "protein family",
            Self::ProteinComplexGroup => "protein complex group",
            Self::NucleicAcid => "nucleic acid",
            Self::ProteinNucleicAcidComplex => "protein nucleic-acid complex",
            Self::SmallMolecule => "small molecule",
            Self::Oligosaccharide => "oligosaccharide",
            Self::Macromolecule => "macromolecule",
            Self::Lipid => "lipid",
            Self::Metal => "metal",
            Self::CellLine => "cell line",
            Self::Organism => "organism",
            Self::Tissue => "tissue",
            Self::Subcellular => "subcellular",
            Self::Phenotype => "phenotype",
            Self::Admet => "ADMET",
            Self::Unchecked => "unchecked",
            Self::NonMolecular => "non-molecular",
            Self::UnknownToChembl => "unknown to ChEMBL",
            Self::Other(raw) => raw,
            Self::Unknown => "type unknown",
        }
    }

    /// At most six characters, for a narrow column.
    pub fn short(&self) -> &str {
        match self {
            Self::SingleProtein => "prot",
            Self::ProteinComplex => "cplx",
            Self::ChimericProtein => "chim",
            Self::ProteinFamily => "fam",
            Self::ProteinComplexGroup => "cgrp",
            Self::NucleicAcid => "nucl",
            Self::ProteinNucleicAcidComplex => "pnuc",
            Self::SmallMolecule => "smol",
            Self::Oligosaccharide => "sugar",
            Self::Macromolecule => "macro",
            Self::Lipid => "lipid",
            Self::Metal => "metal",
            Self::CellLine => "cell",
            Self::Organism => "org",
            Self::Tissue => "tiss",
            Self::Subcellular => "subc",
            Self::Phenotype => "pheno",
            Self::Admet => "admet",
            Self::Unchecked => "unchk",
            Self::NonMolecular => "nonmol",
            Self::UnknownToChembl => "unkn",
            Self::Other(_) => "other",
            Self::Unknown => "?",
        }
    }

    /// Whether a row of this kind measures one named protein.
    pub fn is_one_protein(&self) -> bool {
        matches!(self, Self::SingleProtein | Self::ProteinComplex)
    }
}

/// A part of the table, most interpretable first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Section {
    /// One named protein or a defined complex.
    Proteins,
    /// A fusion construct, such as Bcr/Abl.
    Chimeric,
    /// A family or a group of complexes, where the record does not say which
    /// member.
    Families,
    /// A molecular target that is not a single protein, such as a ribosome.
    /// ChEMBL may name only the kind of molecule, as in "Nucleic Acid".
    Molecules,
    /// Cells, organisms or tissue: a phenotypic readout.
    Phenotypic,
    /// ChEMBL has not tied these to an identified molecular target.
    Unverified,
    /// The type was not looked up, ChEMBL reported none, or it is one this
    /// tool does not recognise.
    UnknownType,
}

impl Section {
    pub const ALL: [Self; 7] = [
        Self::Proteins,
        Self::Chimeric,
        Self::Families,
        Self::Molecules,
        Self::Phenotypic,
        Self::Unverified,
        Self::UnknownType,
    ];

    pub fn heading(self) -> &'static str {
        match self {
            Self::Proteins => "Single proteins and complexes",
            Self::Chimeric => "Chimeric proteins",
            Self::Families => "Protein families and complex groups",
            Self::Molecules => "Other molecular targets",
            Self::Phenotypic => "Cells, organisms and tissue",
            Self::Unverified => "Unchecked, unknown, ADMET and non-molecular",
            Self::UnknownType => "Target type not known",
        }
    }

    /// What a number in this section may and may not be called.
    pub fn describe(self) -> &'static str {
        match self {
            Self::Proteins => "potency at the named protein",
            Self::Chimeric => "potency at a fusion construct, not at either protein on its own",
            Self::Families => {
                "a family or a group of complexes, so the record does not say which member was \
                 measured"
            }
            Self::Molecules => {
                "potency at a molecular target that is not a single protein, such as a nucleic \
                 acid, lipid, metal, sugar or small molecule; some entries name only the kind of \
                 molecule, not which one"
            }
            Self::Phenotypic => {
                "a cell or organism readout, not a potency at a target: it depends on \
                 uptake, efflux, growth and anything else the cell does"
            }
            Self::Unverified => {
                "ChEMBL has not tied these records to an identified molecular target"
            }
            Self::UnknownType => {
                "the target type was not looked up, or ChEMBL reports a type this tool does not \
                 recognise, so the kind of evidence is unknown"
            }
        }
    }
}

/// ChEMBL's `target_type` for each target seen, by ChEMBL ID.
#[derive(Debug, Clone, Default)]
pub struct TargetKinds(BTreeMap<String, TargetKind>);

impl TargetKinds {
    pub fn insert(&mut self, chembl_id: impl Into<String>, target_type: Option<&str>) {
        self.0
            .insert(chembl_id.into(), TargetKind::parse(target_type));
    }

    /// The kind of one target; [`TargetKind::Unknown`] when it was not looked
    /// up, which is never guessed at.
    pub fn get(&self, chembl_id: &str) -> TargetKind {
        self.0
            .get(chembl_id)
            .cloned()
            .unwrap_or(TargetKind::Unknown)
    }

    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// From this fold-change between the smallest and largest value, a median is
/// no longer presented as a central value.
pub const WIDE_SPREAD: f64 = 100.0;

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

    /// True when the values are spread too widely for a median to stand for
    /// them: more than [`WIDE_SPREAD`]-fold overall, or an interquartile
    /// range spanning more than one order of magnitude.
    pub fn is_too_wide(&self) -> bool {
        let wide = |low: f64, high: f64, factor: f64| low > 0.0 && high / low > factor;
        self.has_spread() && (wide(self.min, self.max, WIDE_SPREAD) || wide(self.q1, self.q3, 10.0))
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
    /// What ChEMBL calls this target.
    pub target_kind: TargetKind,
    /// Which part of the table the row belongs in; follows `target_kind`.
    pub section: Section,
    /// Summary of the exact values, or `None` when the group has none.
    pub summary: Option<ValueSummary>,
    /// Why there is no summary; `None` when there is one.
    pub no_summary_because: Option<NoSummary>,
    /// Every record is in exactly one of `n_exact`, `n_censored`,
    /// `n_unknown_relation` and `n_without_value_or_bound`, so those four add
    /// up to this. `n_missing_value` and `n_inactive` overlap them.
    pub n_records: usize,
    /// Records with an `=` value, whether or not the summary uses them.
    pub n_exact: usize,
    /// Records giving a bound, even one ChEMBL records no number for.
    pub n_censored: usize,
    /// Records with a value whose relation is missing, approximate or not
    /// recognised.
    pub n_unknown_relation: usize,
    /// Records with neither a value nor a bound, inactive ones included.
    pub n_without_value_or_bound: usize,
    /// Records with no value that ChEMBL does not report as inactive. One
    /// giving a bound without a number is also in `n_censored`.
    pub n_missing_value: usize,
    /// Records carrying a ChEMBL curation warning.
    pub n_validity_flagged: usize,
    /// Records ChEMBL marks as a potential duplicate of another row.
    pub n_potential_duplicate: usize,
    /// Records measured on another form of the compound, such as a salt.
    pub n_other_form: usize,
    /// Records ChEMBL reports as inactive: a result, not a missing value.
    /// Each is also counted by its relation: ChEMBL often writes an inactive
    /// result as a bound, and otherwise usually gives neither value nor bound.
    pub n_inactive: usize,
    /// Records with no units, folded in from a row that existed only because
    /// inactive records carry none.
    pub n_without_units: usize,
    /// ChEMBL's own pChEMBL values among the records behind `summary`, never
    /// computed here.
    pub n_pchembl: usize,
    /// Median of those pChEMBL values, on their own (already logarithmic)
    /// scale. `None` when no record carries one.
    pub median_pchembl: Option<f64>,
    /// What ChEMBL says about the assays behind this row; `None` unless asked
    /// for with `--assay-confidence`.
    pub confidence: Option<ConfidenceSummary>,
    /// Whether flagged records were allowed into the summary.
    pub validity_flagged_in_summary: bool,
    /// Whether potential duplicates were allowed into the summary.
    pub potential_duplicates_in_summary: bool,
    pub censored_values: Vec<CensoredValue>,
    pub documents: usize,
    pub year_range: Option<(i64, i64)>,
    pub activity_ids: Vec<i64>,
    /// The assays behind the row, for `--assay-confidence`.
    pub assay_ids: Vec<String>,
}

/// What ChEMBL's confidence scores say about the assays behind one row.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
#[non_exhaustive]
pub struct ConfidenceSummary {
    /// Assays whose score is known.
    pub n_assays: usize,
    /// Assays behind the row whose score could not be fetched.
    pub n_unknown: usize,
    pub lowest: Option<i64>,
    pub median: Option<i64>,
    /// ChEMBL's wording for the lowest score.
    pub lowest_description: Option<String>,
}

impl ConfidenceSummary {
    /// A few words for a row's caveats.
    pub fn describe(&self) -> String {
        match (self.lowest, self.median) {
            (Some(lowest), Some(median)) if lowest != median => {
                format!("ChEMBL confidence {lowest}-{median} of 9")
            }
            (Some(lowest), _) => format!("ChEMBL confidence {lowest} of 9"),
            _ => "ChEMBL confidence not known".to_string(),
        }
    }

    /// Build from the scores behind one row. `n_unknown` counts the assays
    /// whose score is not available, which is never read as a low score.
    ///
    /// With an even number of assays the median is the lower of the two
    /// middle scores: a confidence score is a rank, so it is not averaged,
    /// and the summary never reads better than the assays behind it.
    pub fn from_scores(scores: &[i64], n_unknown: usize) -> Self {
        let mut sorted: Vec<i64> = scores.to_vec();
        sorted.sort_unstable();
        let middle = sorted.len().saturating_sub(1) / 2;
        Self {
            n_assays: sorted.len(),
            n_unknown,
            lowest: sorted.first().copied(),
            median: sorted.get(middle).copied(),
            lowest_description: None,
        }
    }
}

impl ActivityGroup {
    /// True when fewer than half of the row's records gave a measurable
    /// number, so the median describes the measurable minority and reads more
    /// potent than the whole row.
    ///
    /// Only records that gave no number at all count against it: a bound, an
    /// inactive result, a missing value or an unusable relation. A record
    /// left out as a potential duplicate or a flagged one carries a number of
    /// its own, so leaving it out says nothing about potency.
    pub fn median_is_from_a_minority(&self) -> bool {
        self.summary.is_some() && self.n_exact * 2 < self.n_records
    }

    /// True when the values are spread too widely to summarise.
    pub fn is_too_wide(&self) -> bool {
        self.summary.as_ref().is_some_and(ValueSummary::is_too_wide)
    }

    /// Records that gave no measurable number: inactive, or a bound.
    pub fn n_not_measurable(&self) -> usize {
        self.n_records - self.n_exact
    }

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
        if self.n_inactive > 0 {
            parts.push(format!("{} reported inactive", self.n_inactive));
        }
        if let Some(confidence) = &self.confidence {
            parts.push(confidence.describe());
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

/// Whether ChEMBL reports that the compound was tested and found inactive.
///
/// An explicit negative is a result: it is counted as one, and kept apart
/// from a value that is simply absent. "Not determined" and the like are
/// absences, not negatives.
pub fn is_reported_inactive(record: &ActivityRecord) -> bool {
    // No allocation: this runs on every record of every fetch.
    let says_inactive = |text: &str| {
        let text = text.trim();
        [
            "inactive",
            "inactive.",
            "not active",
            "not active.",
            "no activity",
        ]
        .iter()
        .any(|known| known.eq_ignore_ascii_case(text))
            // ChEMBL writes, for example,
            // "Inhibition < 50% @ 10 uM and thus dose-reponse curve not measured".
            || ["inhibition <", "inhibition of <"].iter().any(|start| {
                text.len() >= start.len()
                    && text.is_char_boundary(start.len())
                    && text[..start.len()].eq_ignore_ascii_case(start)
            })
    };
    record
        .activity_comment
        .as_deref()
        .is_some_and(says_inactive)
        || record.text_value.as_deref().is_some_and(says_inactive)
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
/// other form of it are pooled, and counted per group. `kinds` says what
/// ChEMBL calls each target, which decides the sections.
pub fn analyse(
    records: &[ActivityRecord],
    compound_id: &str,
    kinds: &TargetKinds,
    filters: &Filters,
) -> Analysis {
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

    let folded = fold_unitless(&mut buckets);

    let mut groups: Vec<ActivityGroup> = buckets
        .into_iter()
        .map(|(key, records)| build_group(key, &records, compound_id, kinds, filters))
        .collect();
    order_groups(&mut groups);

    let notes = build_notes(&counts, &groups, folded, filters);

    Analysis {
        filters: filters.clone(),
        counts,
        groups,
        notes,
    }
}

/// Fold records with no units into the row they belong to, and return how
/// many moved.
///
/// ChEMBL reports an inactive result with neither a value nor a unit. Such
/// records would otherwise form a row of their own beside the measurements of
/// the same target and type, inflating the row and target counts. They are
/// folded in as counts only, since they carry no number to summarise. With
/// more than one candidate unit, which row they belong to would be a guess,
/// so they stay where they are.
///
/// A record that carries a number but no unit is never folded: its number is
/// not in the row's unit, and assuming one would summarise a fraction of
/// control as a percentage. Those records keep a unit-less row of their own,
/// with their own median.
fn fold_unitless(buckets: &mut BTreeMap<GroupKey, Vec<&ActivityRecord>>) -> usize {
    // Index the rows that do have a unit once, rather than scanning every key
    // again for each unit-less row: a large compound has thousands of rows.
    let mut unitless: Vec<GroupKey> = Vec::new();
    let mut by_row: BTreeMap<RowWithoutUnit, Vec<GroupKey>> = BTreeMap::new();
    for key in buckets.keys() {
        if key.units.is_none() {
            unitless.push(key.clone());
        } else {
            by_row
                .entry(row_without_unit(key))
                .or_default()
                .push(key.clone());
        }
    }

    let mut folded = 0;
    for key in unitless {
        // With more than one candidate unit, which row the records belong to
        // would be a guess, so they stay where they are.
        let Some([target]) = by_row.get(&row_without_unit(&key)).map(Vec::as_slice) else {
            continue;
        };
        let target = target.clone();
        let Some(records) = buckets.remove(&key) else {
            continue;
        };
        // Only a record with no number may join a row in another unit. One
        // that carries a number stays behind, so it is summarised on its own
        // rather than read as the row's unit.
        let (movable, valued): (Vec<&ActivityRecord>, Vec<&ActivityRecord>) = records
            .into_iter()
            .partition(|record| record.value.is_none());
        if !valued.is_empty() {
            buckets.insert(key, valued);
        }
        if !movable.is_empty() {
            // Only what actually moved is counted, so the note stays true.
            folded += movable.len();
            buckets.entry(target).or_default().extend(movable);
        }
    }
    folded
}

/// A row's identity apart from its unit.
type RowWithoutUnit = (String, Option<String>, AssayType, String);

fn row_without_unit(key: &GroupKey) -> RowWithoutUnit {
    (
        key.target.chembl_id.clone(),
        key.variant.clone(),
        key.assay_type.clone(),
        key.standard_type.clone(),
    )
}

/// Order the table: sections first, then the targets with the most
/// measurements, keeping each target's own rows together with its binding
/// constants (Ki, Kd) before its functional numbers.
fn order_groups(groups: &mut Vec<ActivityGroup>) {
    let n = |group: &ActivityGroup| group.summary.as_ref().map_or(0, |s| s.n);
    let median = |group: &ActivityGroup| group.summary.as_ref().map(|s| s.median);

    // The largest n each target reaches, so a target's rows stay together
    // wherever its best row sits.
    let mut best: BTreeMap<(Section, &str), usize> = BTreeMap::new();
    for group in groups.iter() {
        let key = (group.section, group.key.target.chembl_id.as_str());
        let entry = best.entry(key).or_default();
        *entry = (*entry).max(n(group));
    }
    // One key per row, built once: a compound with a thousand targets would
    // otherwise rebuild them on every comparison.
    let keys: Vec<Ranking> = groups
        .iter()
        .map(|group| {
            (
                group.section,
                Reverse(
                    best.get(&(group.section, group.key.target.chembl_id.as_str()))
                        .copied()
                        .unwrap_or(0),
                ),
                group.key.target.chembl_id.clone(),
                // Within one target: the normal form first, then by
                // measurement type, then the larger sample.
                group.key.variant.clone(),
                type_rank(&group.key.standard_type),
                Reverse(n(group)),
            )
        })
        .collect();

    let mut ordered: Vec<(Ranking, ActivityGroup)> =
        keys.into_iter().zip(std::mem::take(groups)).collect();
    ordered.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| compare_optional(median(&a.1), median(&b.1)))
            .then_with(|| a.1.key.cmp(&b.1.key))
    });
    groups.extend(ordered.into_iter().map(|(_, group)| group));
}

/// Where a row sits in the table, as far as plain ordering takes it.
type Ranking = (
    Section,
    Reverse<usize>,
    String,
    Option<String>,
    (u8, String),
    Reverse<usize>,
);

/// Binding constants first, then the functional measurements, then the rest.
/// Km is a substrate constant, not a potency, so it never ranks with Ki.
pub(crate) fn type_rank(standard_type: &str) -> (u8, String) {
    let upper = standard_type.to_ascii_uppercase();
    let rank = match upper.as_str() {
        "KI" => 0,
        "KD" => 1,
        "IC50" => 2,
        "EC50" => 3,
        "POTENCY" => 4,
        "KM" => 9,
        _ => 5,
    };
    (rank, upper)
}

fn build_group(
    key: GroupKey,
    records: &[&ActivityRecord],
    compound_id: &str,
    kinds: &TargetKinds,
    filters: &Filters,
) -> ActivityGroup {
    let mut exact_values: Vec<f64> = Vec::new();
    let mut censored_values: Vec<CensoredValue> = Vec::new();
    let mut documents: Vec<&str> = Vec::new();
    let mut activity_ids: Vec<i64> = Vec::with_capacity(records.len());
    let mut assay_ids: Vec<String> = Vec::new();
    let (mut n_exact, mut n_censored, mut n_unknown, mut n_missing) = (0, 0, 0, 0);
    let (mut n_flagged, mut n_duplicate, mut n_other_form) = (0, 0, 0);
    let (mut n_inactive, mut n_without_units) = (0, 0);
    let mut n_without_value_or_bound = 0;
    let mut pchembl_values: Vec<f64> = Vec::new();
    let (mut left_out_flagged, mut left_out_duplicate) = (false, false);
    let mut year_min: Option<i64> = None;
    let mut year_max: Option<i64> = None;

    for record in records {
        // Only records with no number are ever folded in from another unit;
        // see `fold_unitless`. A number in a different unit would be
        // summarised as if it were in this row's, so it must never get here.
        debug_assert!(
            record.units == key.units || record.value.is_none(),
            "activity {} carries {:?} in a {:?} row",
            record.activity_id,
            record.units,
            key.units
        );
        activity_ids.push(record.activity_id);
        if let Some(assay) = record.assay_chembl_id.as_deref()
            && !assay_ids.iter().any(|seen| seen == assay)
        {
            assay_ids.push(assay.to_string());
        }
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
        let inactive = is_reported_inactive(record);
        if inactive {
            n_inactive += 1;
        }
        if record.units.is_none() {
            n_without_units += 1;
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
            // An inactive result is counted as the result it is, not as a
            // value that happens to be absent.
            if !inactive {
                n_missing += 1;
            }
            if record.relation.is_censored() {
                n_censored += 1;
                censored_values.push(CensoredValue {
                    relation: record.relation.clone(),
                    value: None,
                });
            } else {
                n_without_value_or_bound += 1;
            }
            continue;
        }

        match &record.relation {
            Relation::Exact => {
                n_exact += 1;
                if exclusion_reason(record, filters).is_none() {
                    exact_values.extend(record.value);
                    // ChEMBL's own pChEMBL, from the same records as the
                    // median, and only where ChEMBL gives one.
                    pchembl_values.extend(record.pchembl_value.filter(|value| value.is_finite()));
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

    debug_assert_eq!(
        n_exact + n_censored + n_unknown + n_without_value_or_bound,
        records.len(),
        "every record is counted once by its relation"
    );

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

    // pChEMBL is already a logarithm, so its median is a linear one.
    let pchembl = ValueSummary::from_values(&pchembl_values, Scale::Linear);

    let target_kind = kinds.get(&key.target.chembl_id);
    ActivityGroup {
        section: target_kind.section(),
        target_kind,
        key,
        summary,
        no_summary_because,
        n_records: records.len(),
        n_exact,
        n_censored,
        n_unknown_relation: n_unknown,
        n_without_value_or_bound,
        n_missing_value: n_missing,
        n_validity_flagged: n_flagged,
        n_potential_duplicate: n_duplicate,
        n_other_form,
        n_inactive,
        n_without_units,
        n_pchembl: pchembl_values.len(),
        median_pchembl: pchembl.as_ref().map(|summary| summary.median),
        confidence: None,
        validity_flagged_in_summary: filters.include_validity_flagged,
        potential_duplicates_in_summary: filters.include_potential_duplicates,
        censored_values,
        documents: documents.len(),
        year_range: match (year_min, year_max) {
            (Some(lo), Some(hi)) => Some((lo, hi)),
            _ => None,
        },
        activity_ids,
        assay_ids,
    }
}

fn build_notes(
    counts: &RecordCounts,
    groups: &[ActivityGroup],
    folded: usize,
    filters: &Filters,
) -> Vec<String> {
    let mut notes = Vec::new();

    if counts.fetched == 0 {
        notes.push(if filters.activity_types.is_empty() {
            "ChEMBL returned no activity records for this compound.".to_string()
        } else {
            // Only these types were asked for, so nothing is known about others.
            format!(
                "ChEMBL returned no {} records for this compound. It may have other measurement types (--activity-type all).",
                filters.activity_types.join(", ")
            )
        });
        notes.extend(spelling_note(filters));
        return notes;
    }
    if counts.kept == 0 {
        notes.push("Every fetched record was removed by the filters above.".to_string());
        notes.extend(spelling_note(filters));
    }

    // How many rows each section holds, whatever --limit shows.
    for section in Section::ALL {
        let rows = groups.iter().filter(|g| g.section == section).count();
        if rows > 0 {
            notes.push(section_note(section, rows));
        }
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

    let inactive: usize = groups.iter().map(|g| g.n_inactive).sum();
    if inactive > 0 {
        notes.push(format!(
            "{inactive} record(s) report the compound as inactive at the concentration tested. That is a result, not a missing value, and it is counted per row."
        ));
    }

    if folded > 0 {
        notes.push(format!(
            "{folded} record(s) carry neither a value nor units, usually because they report an inactive result. They are counted in the row of the same target and measurement type rather than forming a row of their own."
        ));
    }

    let unitless_rows = groups
        .iter()
        .filter(|g| g.key.units.is_none() && g.summary.is_some())
        .count();
    if unitless_rows > 0 {
        notes.push(format!(
            "{unitless_rows} row(s) hold values ChEMBL records without units (UNIT 'none'). They are summarised on their own, never counted in a row that has a unit: a bare number is not known to be a percentage."
        ));
    }

    let biased = groups
        .iter()
        .filter(|g| g.median_is_from_a_minority())
        .count();
    if biased > 0 {
        notes.push(format!(
            "{biased} row(s) have a median resting on fewer than half of their records, because only the measurable values can be summarised. Such a median is biased towards potency: read it with the row's bound and inactive counts."
        ));
    }

    let wide = groups.iter().filter(|g| g.is_too_wide()).count();
    if wide > 0 {
        notes.push(format!(
            "{wide} row(s) span more than {WIDE_SPREAD:.0}-fold, or an interquartile range of more than ten-fold. A median does not stand for values that far apart; it usually means different assay formats or conditions were pooled."
        ));
    }

    let reciprocal = groups.iter().filter(|g| g.key.is_reciprocal()).count();
    if reciprocal > 0 {
        notes.push(format!(
            "{reciprocal} row(s) are in a reciprocal unit such as M-1, usually an association constant: a larger value means tighter binding, the opposite of the other rows. They are shown as ChEMBL records them, never converted."
        ));
    }

    let conditions = |types: [&str; 4]| -> bool {
        groups
            .iter()
            .any(|g| types.contains(&g.key.standard_type.to_ascii_uppercase().as_str()))
    };
    if conditions(["IC50", "EC50", "GI50", "POTENCY"]) {
        notes.push(
            "IC50 and EC50 depend on the assay's own conditions: for a kinase on the ATP concentration (Cheng-Prusoff), for cells on seeding density and incubation time. Numbers from different papers are therefore not directly comparable. Ki and Kd do not depend on them."
                .to_string(),
        );
    }

    let pchembl: usize = groups.iter().map(|g| g.n_pchembl).sum();
    if pchembl > 0 {
        notes.push(format!(
            "{pchembl} record(s) carry ChEMBL's own pChEMBL value (-log10 of the molar value, so 9 is 1 nM). It is shown as ChEMBL gives it, never computed or filled in here."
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

/// What one section holds, and how many rows of it the report has.
///
/// The table already says what each section means, above its rows, so this
/// gives only the count. Built in one place so a filter applied after the
/// notes (such as `--assay-confidence`) can restate the count without the two
/// disagreeing.
pub fn section_note(section: Section, rows: usize) -> String {
    format!("{rows} row(s) under \"{}\".", section.heading())
}

/// A warning about case when a filter named a type whose spelling is not
/// known, since ChEMBL matches `standard_type` exactly.
fn spelling_note(filters: &Filters) -> Option<String> {
    let unknown: Vec<&str> = filters
        .activity_types
        .iter()
        .filter(|kind| !is_known_standard_type(kind))
        .map(String::as_str)
        .collect();
    if unknown.is_empty() {
        return None;
    }
    Some(format!(
        "ChEMBL matches a measurement type's spelling exactly, capital letters included, and {} was sent as typed. An empty result may be the spelling rather than an absence of data.",
        unknown.join(", ")
    ))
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
    /// No target type looked up, as in a run without the network.
    fn kinds() -> TargetKinds {
        TargetKinds::default()
    }

    /// Types for the targets a test names.
    fn kinds_of(pairs: &[(&str, &str)]) -> TargetKinds {
        let mut kinds = TargetKinds::default();
        for (id, kind) in pairs {
            kinds.insert(*id, Some(*kind));
        }
        kinds
    }

    use super::*;

    #[test]
    fn no_records_of_some_types_is_not_reported_as_no_records_at_all() {
        let limited = Filters {
            activity_types: vec!["ratio".to_string()],
            ..Filters::default()
        };
        let notes = analyse(&[], "CHEMBL941", &kinds(), &limited)
            .notes
            .join("\n");
        assert!(
            notes.contains("no ratio records") && notes.contains("--activity-type"),
            "{notes}"
        );

        let all = Filters {
            activity_types: Vec::new(),
            ..Filters::default()
        };
        assert_eq!(
            analyse(&[], "CHEMBL941", &kinds(), &all).notes,
            ["ChEMBL returned no activity records for this compound."]
        );
    }
    use chembl_api::TargetRef;

    /// A record with some fields changed.
    fn with(mut record: ActivityRecord, edit: impl FnOnce(&mut ActivityRecord)) -> ActivityRecord {
        edit(&mut record);
        record
    }

    /// A human target.
    fn target(id: &str, name: &str) -> TargetRef {
        let mut target = TargetRef::new(id);
        target.pref_name = Some(name.to_string());
        target.organism = Some("Homo sapiens".to_string());
        target
    }

    /// A record with no value, as ChEMBL reports an inactive result.
    fn inactive(id: i64, target: &str, comment: &str, units: Option<&str>) -> ActivityRecord {
        with(record(id, target, "B", "IC50", "=", None), |r| {
            r.activity_comment = Some(comment.to_string());
            r.value = None;
            r.units = units.map(str::to_string);
            r.relation = Relation::parse(None);
        })
    }

    /// Every `target_type` ChEMBL uses, and what this tool reads it as.
    const CHEMBL_TARGET_TYPES: [(&str, TargetKind, Section); 26] = [
        (
            "SINGLE PROTEIN",
            TargetKind::SingleProtein,
            Section::Proteins,
        ),
        (
            "PROTEIN COMPLEX",
            TargetKind::ProteinComplex,
            Section::Proteins,
        ),
        (
            "CHIMERIC PROTEIN",
            TargetKind::ChimericProtein,
            Section::Chimeric,
        ),
        (
            "PROTEIN FAMILY",
            TargetKind::ProteinFamily,
            Section::Families,
        ),
        (
            "PROTEIN-PROTEIN INTERACTION",
            TargetKind::ProteinFamily,
            Section::Families,
        ),
        (
            "SELECTIVITY GROUP",
            TargetKind::ProteinFamily,
            Section::Families,
        ),
        (
            "PROTEIN COMPLEX GROUP",
            TargetKind::ProteinComplexGroup,
            Section::Families,
        ),
        ("NUCLEIC-ACID", TargetKind::NucleicAcid, Section::Molecules),
        (
            "PROTEIN NUCLEIC-ACID COMPLEX",
            TargetKind::ProteinNucleicAcidComplex,
            Section::Molecules,
        ),
        (
            "SMALL MOLECULE",
            TargetKind::SmallMolecule,
            Section::Molecules,
        ),
        (
            "OLIGOSACCHARIDE",
            TargetKind::Oligosaccharide,
            Section::Molecules,
        ),
        (
            "MACROMOLECULE",
            TargetKind::Macromolecule,
            Section::Molecules,
        ),
        ("LIPID", TargetKind::Lipid, Section::Molecules),
        ("METAL", TargetKind::Metal, Section::Molecules),
        ("CELL-LINE", TargetKind::CellLine, Section::Phenotypic),
        ("ORGANISM", TargetKind::Organism, Section::Phenotypic),
        ("TISSUE", TargetKind::Tissue, Section::Phenotypic),
        ("SUBCELLULAR", TargetKind::Subcellular, Section::Phenotypic),
        ("PHENOTYPE", TargetKind::Phenotype, Section::Phenotypic),
        ("ADMET", TargetKind::Admet, Section::Unverified),
        ("UNCHECKED", TargetKind::Unchecked, Section::Unverified),
        (
            "NON-MOLECULAR",
            TargetKind::NonMolecular,
            Section::Unverified,
        ),
        ("NO TARGET", TargetKind::NonMolecular, Section::Unverified),
        ("UNDEFINED", TargetKind::NonMolecular, Section::Unverified),
        ("UNKNOWN", TargetKind::UnknownToChembl, Section::Unverified),
        ("", TargetKind::Unknown, Section::UnknownType),
    ];

    #[test]
    fn every_chembl_target_type_has_a_kind_and_a_section() {
        for (raw, kind, section) in CHEMBL_TARGET_TYPES {
            for spelling in [raw.to_string(), raw.to_lowercase(), format!(" {raw} ")] {
                let parsed = TargetKind::parse(Some(&spelling));
                assert_eq!(parsed, kind, "{spelling:?}");
                assert_eq!(parsed.section(), section, "{spelling:?}");
            }
            // The interactive view's KIND column is six characters wide.
            assert!(kind.short().chars().count() <= 6, "{raw:?}");
            // Only the first section may be called potency at a named protein.
            assert_eq!(
                kind.is_one_protein(),
                section == Section::Proteins,
                "{raw:?}"
            );
        }
    }

    #[test]
    fn a_group_of_complexes_is_not_a_named_protein() {
        let group = TargetKind::parse(Some("PROTEIN COMPLEX GROUP"));
        assert!(!group.is_one_protein());
        assert_eq!(group.section(), Section::Families);
        assert_eq!(group.label(), "protein complex group");
        assert!(group.section().describe().contains("group of complexes"));

        let complex = TargetKind::parse(Some("PROTEIN COMPLEX"));
        assert!(complex.is_one_protein());
        assert_eq!(complex.section(), Section::Proteins);
    }

    #[test]
    fn a_molecular_target_that_is_not_a_protein_is_not_called_untargeted() {
        let kind = TargetKind::parse(Some("NUCLEIC-ACID"));
        assert!(!kind.section().describe().contains("has not tied"));
        assert!(kind.section().describe().contains("not a single protein"));
        // ChEMBL calls one of these just "Nucleic Acid".
        assert!(!kind.section().describe().contains("named molecule"));
        assert!(
            kind.section()
                .describe()
                .contains("only the kind of molecule")
        );
    }

    #[test]
    fn an_unrecognised_type_is_unknown_rather_than_untargeted() {
        let kind = TargetKind::parse(Some("Something New"));
        assert_eq!(kind, TargetKind::Other("Something New".to_string()));
        assert_eq!(kind.label(), "Something New", "kept as ChEMBL wrote it");
        assert_eq!(kind.section(), Section::UnknownType);
        assert!(kind.section().describe().contains("does not recognise"));
    }

    #[test]
    fn unknown_to_chembl_is_not_the_same_as_not_looked_up() {
        let chembl_says_so = TargetKind::parse(Some("UNKNOWN"));
        let never_asked = TargetKinds::default().get("CHEMBL1");
        assert_ne!(chembl_says_so, never_asked);
        assert_ne!(chembl_says_so.section(), never_asked.section());
        assert_ne!(chembl_says_so.label(), never_asked.label());
        assert_ne!(chembl_says_so.short(), never_asked.short());
    }

    #[test]
    fn the_sections_are_listed_in_the_order_they_sort_in() {
        assert!(Section::ALL.is_sorted());
        for (_, _, section) in CHEMBL_TARGET_TYPES {
            assert!(Section::ALL.contains(&section), "{section:?}");
        }
    }

    #[test]
    fn the_molecules_section_is_counted_and_limited_like_any_other() {
        let mut records: Vec<ActivityRecord> = (1..=3)
            .map(|id| record(id, &format!("CHEMBL{id}"), "B", "IC50", "=", Some(10.0)))
            .collect();
        records.push(record(4, "CHEMBL4", "B", "IC50", "=", Some(10.0)));
        records.push(record(5, "CHEMBL5", "F", "IC50", "=", Some(10.0)));
        let kinds = kinds_of(&[
            ("CHEMBL1", "NUCLEIC-ACID"),
            ("CHEMBL2", "LIPID"),
            ("CHEMBL3", "METAL"),
            ("CHEMBL4", "SINGLE PROTEIN"),
            ("CHEMBL5", "CELL-LINE"),
        ]);
        let analysis = analyse(&records, "CHEMBL941", &kinds, &Filters::default());

        let note = section_note(Section::Molecules, 3);
        assert_eq!(note, "3 row(s) under \"Other molecular targets\".");
        assert!(analysis.notes.contains(&note), "{:?}", analysis.notes);

        let shown: Vec<Section> = crate::ui::shown_rows(&analysis.groups, 2)
            .into_iter()
            .map(|row| analysis.groups[row].section)
            .collect();
        assert_eq!(
            shown,
            [
                Section::Proteins,
                Section::Molecules,
                Section::Molecules,
                Section::Phenotypic,
            ],
            "two of the three, between the proteins and the cells"
        );
    }

    /// The record counts a consumer may add up, and the ones they may not.
    #[test]
    fn every_record_is_counted_once_by_its_relation() {
        let valueless = |id: i64, relation: &str, comment: Option<&str>| {
            with(record(id, "CHEMBL1862", "B", "IC50", relation, None), |r| {
                r.activity_comment = comment.map(str::to_string)
            })
        };
        let records = vec![
            // With a value: exact, a bound, and no usable relation.
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            record(2, "CHEMBL1862", "B", "IC50", ">", Some(10_000.0)),
            record(3, "CHEMBL1862", "B", "IC50", "~", Some(10.0)),
            record(4, "CHEMBL1862", "B", "IC50", "", Some(10.0)),
            // An inactive result that does carry a number.
            with(
                record(5, "CHEMBL1862", "B", "IC50", "=", Some(20_000.0)),
                |r| r.activity_comment = Some("Not active".to_string()),
            ),
            // Without one: inactive or not, a bound or not.
            valueless(6, ">", Some("Not active")),
            valueless(7, "", Some("Not active")),
            valueless(8, ">", None),
            valueless(9, "", None),
            // '=' with nothing after it is not an exact value.
            valueless(10, "=", None),
        ];
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
        assert_eq!(analysis.groups.len(), 1);
        let group = &analysis.groups[0];

        assert_eq!(group.n_exact, 2);
        assert_eq!(group.n_censored, 3, "with a number or without");
        assert_eq!(group.n_unknown_relation, 2);
        assert_eq!(group.n_without_value_or_bound, 3, "inactive or not");
        assert_eq!(
            group.n_exact
                + group.n_censored
                + group.n_unknown_relation
                + group.n_without_value_or_bound,
            group.n_records,
        );
        // These two overlap the four, and each other not at all.
        assert_eq!(group.n_inactive, 3);
        assert_eq!(group.n_missing_value, 3, "records 8, 9 and 10");
    }

    #[test]
    fn only_a_reciprocal_concentration_is_read_as_one() {
        for unit in [
            "M-1", " M-1 ", "uM-1", "mM-1", "nM-1", "M^-1", "M^(-1)", "M⁻¹", "1/M", "/uM", "/M",
            "10'5/M", "10'5 M-1", "10^4 M-1", "10'-3/nM",
        ] {
            assert!(is_per_molar(unit), "{unit:?}");
        }
        // Concentrations, rates, lengths, and things that are not units. ChEMBL
        // records Ki and Kd in `s-1` too, where larger is not tighter.
        for unit in [
            "nM", "M", "ug.mL-1", "ug.mL-2", "s-1", "min-1", "M-1 s-1", "M-1.s-1", "/M/s", "mm-1",
            "cm-1", "10'-11uM", "10'5", "%", "-1", "/", "1/", "", "M-2", "L-1", "kM-1",
        ] {
            assert!(!is_per_molar(unit), "{unit:?}");
        }
    }

    #[test]
    fn a_reciprocal_row_says_larger_is_tighter_and_is_not_converted() {
        let records = vec![
            record(1, "CHEMBL345", "B", "Ki", "=", Some(10.0)),
            with(record(2, "CHEMBL345", "B", "Ki", "=", Some(2.0e6)), |r| {
                r.units = Some("M-1".to_string())
            }),
        ];
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
        let medians: Vec<(Option<&str>, bool, f64)> = analysis
            .groups
            .iter()
            .map(|g| {
                (
                    g.key.units.as_deref(),
                    g.key.is_reciprocal(),
                    g.summary.as_ref().expect("a median").median,
                )
            })
            .collect();
        assert!(medians.contains(&(Some("M-1"), true, 2.0e6)), "{medians:?}");
        assert!(medians.contains(&(Some("nM"), false, 10.0)), "{medians:?}");
        let notes = analysis.notes.join("\n");
        assert!(
            notes.contains("1 row(s) are in a reciprocal unit")
                && notes.contains("a larger value means tighter binding"),
            "{notes}"
        );

        let plain = analyse(&records[..1], "CHEMBL941", &kinds(), &Filters::default());
        assert!(!plain.notes.join("\n").contains("reciprocal"));
    }

    #[test]
    fn rows_are_sectioned_by_what_chembl_calls_the_target() {
        let records = vec![
            // The cell line has the most measurements, and still comes after
            // the proteins: it is a different kind of evidence.
            record(1, "CHEMBL385", "F", "IC50", "=", Some(100.0)),
            record(2, "CHEMBL385", "F", "IC50", "=", Some(200.0)),
            record(3, "CHEMBL385", "F", "IC50", "=", Some(300.0)),
            record(4, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            record(5, "CHEMBL1862", "B", "Ki", "=", Some(20.0)),
            record(6, "CHEMBL2096618", "B", "IC50", "=", Some(30.0)),
            record(7, "CHEMBL2111414", "B", "IC50", "=", Some(40.0)),
            record(8, "CHEMBL3879801", "U", "IC50", "=", Some(50.0)),
            record(9, "CHEMBL9999", "B", "IC50", "=", Some(60.0)),
            record(10, "CHEMBL2311221", "B", "IC50", "=", Some(70.0)),
        ];
        let kinds = kinds_of(&[
            ("CHEMBL2311221", "NUCLEIC-ACID"),
            ("CHEMBL1862", "SINGLE PROTEIN"),
            ("CHEMBL385", "CELL-LINE"),
            ("CHEMBL2096618", "CHIMERIC PROTEIN"),
            ("CHEMBL2111414", "PROTEIN FAMILY"),
            ("CHEMBL3879801", "NON-MOLECULAR"),
        ]);
        let analysis = analyse(&records, "CHEMBL941", &kinds, &Filters::default());

        let order: Vec<(Section, &str, &str)> = analysis
            .groups
            .iter()
            .map(|group| {
                (
                    group.section,
                    group.key.target.chembl_id.as_str(),
                    group.key.standard_type.as_str(),
                )
            })
            .collect();
        assert_eq!(
            order,
            [
                // Ki before IC50 for the same protein.
                (Section::Proteins, "CHEMBL1862", "Ki"),
                (Section::Proteins, "CHEMBL1862", "IC50"),
                (Section::Chimeric, "CHEMBL2096618", "IC50"),
                (Section::Families, "CHEMBL2111414", "IC50"),
                (Section::Molecules, "CHEMBL2311221", "IC50"),
                (Section::Phenotypic, "CHEMBL385", "IC50"),
                (Section::Unverified, "CHEMBL3879801", "IC50"),
                // Never looked up, so never assumed to be a protein.
                (Section::UnknownType, "CHEMBL9999", "IC50"),
            ]
        );
        assert_eq!(analysis.groups[0].target_kind, TargetKind::SingleProtein);
        assert!(analysis.groups[0].target_kind.is_one_protein());
        for group in &analysis.groups[2..] {
            assert!(!group.target_kind.is_one_protein(), "{:?}", group.section);
        }

        // Each section is counted once in the notes. What it means is said
        // above its rows, and not again here.
        for section in Section::ALL {
            let rows = order.iter().filter(|(s, _, _)| *s == section).count();
            assert!(
                analysis.notes.contains(&section_note(section, rows)),
                "{section:?}: {:?}",
                analysis.notes
            );
            assert!(
                !analysis.notes.join("\n").contains(section.describe()),
                "{section:?} is described again"
            );
        }
        assert!(
            Section::Phenotypic
                .describe()
                .contains("a cell or organism readout, not a potency at a target")
        );
        assert!(
            Section::UnknownType
                .describe()
                .contains("the target type was not looked up")
        );
    }

    #[test]
    fn an_inactive_comment_is_a_result_not_a_missing_value() {
        let records = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            inactive(2, "CHEMBL1862", "Inactive", Some("nM")),
            inactive(3, "CHEMBL1862", "Inhibition < 50% @ 10 uM", Some("nM")),
            inactive(4, "CHEMBL1862", "not active", Some("nM")),
            // Not a negative result: nobody measured it.
            inactive(5, "CHEMBL1862", "Not Determined", Some("nM")),
        ];
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
        let group = &analysis.groups[0];

        assert_eq!(group.n_records, 5);
        assert_eq!(
            group.n_inactive, 3,
            "inactive, inhibition < 50%, not active"
        );
        assert_eq!(group.n_missing_value, 1, "only the undetermined one");
        assert_eq!(group.summary.as_ref().expect("a median").n, 1);
        assert!(
            group
                .missing_note()
                .expect("a note")
                .contains("3 reported inactive")
        );

        let notes = analysis.notes.join("\n");
        assert!(notes.contains("report the compound as inactive"), "{notes}");
    }

    #[test]
    fn a_median_from_a_minority_of_the_records_says_so() {
        let bounded = |id: i64| record(id, "CHEMBL1862", "B", "IC50", ">", Some(10_000.0));
        // Two of five measurable: a minority.
        let minority = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            record(2, "CHEMBL1862", "B", "IC50", "=", Some(20.0)),
            bounded(3),
            bounded(4),
            bounded(5),
        ];
        let analysis = analyse(&minority, "CHEMBL941", &kinds(), &Filters::default());
        assert!(analysis.groups[0].median_is_from_a_minority());
        assert!(analysis.notes.join("\n").contains("biased towards potency"),);

        // Three of five: not a minority, so no warning.
        let majority = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            record(2, "CHEMBL1862", "B", "IC50", "=", Some(20.0)),
            record(3, "CHEMBL1862", "B", "IC50", "=", Some(30.0)),
            bounded(4),
            bounded(5),
        ];
        let analysis = analyse(&majority, "CHEMBL941", &kinds(), &Filters::default());
        assert!(!analysis.groups[0].median_is_from_a_minority());
        assert!(!analysis.notes.join("\n").contains("biased towards potency"),);
    }

    #[test]
    fn a_row_spread_wider_than_a_hundredfold_is_marked_at_the_boundary() {
        let spread = |max: f64| {
            vec![
                record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
                record(2, "CHEMBL1862", "B", "IC50", "=", Some(30.0)),
                record(3, "CHEMBL1862", "B", "IC50", "=", Some(100.0)),
                record(4, "CHEMBL1862", "B", "IC50", "=", Some(max)),
            ]
        };
        // Exactly 100-fold is not yet too wide.
        let edge = analyse(&spread(1_000.0), "CHEMBL941", &kinds(), &Filters::default());
        assert_eq!(
            edge.groups[0]
                .summary
                .as_ref()
                .expect("a median")
                .fold_range(),
            Some(100.0)
        );
        assert!(!edge.groups[0].is_too_wide());

        let wider = analyse(&spread(1_001.0), "CHEMBL941", &kinds(), &Filters::default());
        assert!(wider.groups[0].is_too_wide());
        // The row is still reported in full.
        let summary = wider.groups[0].summary.as_ref().expect("a median");
        assert_eq!(summary.n, 4);
        assert!(summary.min > 0.0 && summary.max > summary.min);
        assert!(
            wider
                .notes
                .join("\n")
                .contains("assay formats or conditions were pooled")
        );
    }

    #[test]
    fn records_without_units_do_not_form_a_row_of_their_own() {
        let records = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            record(2, "CHEMBL1862", "B", "IC50", "=", Some(20.0)),
            inactive(3, "CHEMBL1862", "Inactive", None),
            inactive(4, "CHEMBL1862", "Inhibition < 50% @ 10 uM", None),
        ];
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());

        assert_eq!(analysis.groups.len(), 1, "no separate unit-less row");
        assert_eq!(analysis.targets(), 1);
        let group = &analysis.groups[0];
        assert_eq!(group.key.units.as_deref(), Some("nM"));
        assert_eq!(group.n_records, 4);
        assert_eq!(group.n_without_units, 2);
        assert_eq!(group.n_inactive, 2);
        assert_eq!(group.summary.as_ref().expect("a median").n, 2);
        assert!(
            analysis
                .notes
                .join("\n")
                .contains("rather than forming a row of their own")
        );

        // With two candidate units, which row they belong to would be a
        // guess, so they stay apart.
        let mut ambiguous = records.clone();
        ambiguous.push(with(
            record(5, "CHEMBL1862", "B", "IC50", "=", Some(1.0)),
            |r| r.units = Some("uM".to_string()),
        ));
        let analysis = analyse(&ambiguous, "CHEMBL941", &kinds(), &Filters::default());
        assert_eq!(analysis.groups.len(), 3);
        assert!(
            analysis
                .groups
                .iter()
                .any(|group| group.key.units.is_none() && group.n_records == 2)
        );
    }

    /// A record with no units but a number of its own is not in the row's
    /// unit: ChEMBL records fractions of control that way, and pooling them
    /// with percentages would summarise two different quantities as one.
    #[test]
    fn a_value_without_units_is_never_folded_into_a_row_that_has_one() {
        let unitless_value = |id: i64, value: f64| {
            with(
                record(id, "CHEMBL1862", "B", "IC50", "=", Some(value)),
                |r| r.units = None,
            )
        };
        let records = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            record(2, "CHEMBL1862", "B", "IC50", "=", Some(20.0)),
            inactive(3, "CHEMBL1862", "Inactive", None),
            inactive(4, "CHEMBL1862", "Not active", None),
            unitless_value(5, 1.24),
        ];
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());

        assert_eq!(analysis.groups.len(), 2, "the value keeps a row of its own");
        let measured = analysis
            .groups
            .iter()
            .find(|group| group.key.units.as_deref() == Some("nM"))
            .expect("the nM row");
        // The two records with no value fold in; the fold changes neither the
        // median nor its sample size.
        assert_eq!(measured.n_records, 4);
        assert_eq!(measured.n_without_units, 2);
        let summary = measured.summary.as_ref().expect("a median");
        assert_eq!(summary.n, 2);
        assert_eq!(summary.max, 20.0, "1.24 is not in this row");

        let bare = analysis
            .groups
            .iter()
            .find(|group| group.key.units.is_none())
            .expect("the unit-less row");
        assert_eq!(bare.n_records, 1);
        assert_eq!(bare.summary.as_ref().expect("its own median").median, 1.24);

        // The invariant the fixtures test asserts, on data that holds a
        // counterexample: only a record with no value crosses units.
        for group in &analysis.groups {
            for id in &group.activity_ids {
                let record = records
                    .iter()
                    .find(|r| r.activity_id == *id)
                    .expect("a grouped record");
                if record.units != group.key.units {
                    assert_eq!(record.units, None, "activity {id}");
                    assert_eq!(record.value, None, "activity {id}");
                }
            }
        }

        // Only what moved is counted, so the note stays true.
        assert_eq!(
            analysis
                .notes
                .iter()
                .filter(|note| note.contains("2 record(s) carry neither a value nor units"))
                .count(),
            1,
            "{:?}",
            analysis.notes
        );
    }

    #[test]
    fn unit_less_records_that_all_carry_values_fold_nowhere() {
        let unitless_value = |id: i64, value: f64| {
            with(
                record(id, "CHEMBL1862", "B", "IC50", "=", Some(value)),
                |r| r.units = None,
            )
        };
        let records = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            unitless_value(2, 0.97),
            unitless_value(3, 1.02),
        ];
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());

        assert_eq!(analysis.groups.len(), 2);
        let bare = analysis
            .groups
            .iter()
            .find(|group| group.key.units.is_none())
            .expect("the unit-less row");
        assert_eq!(bare.n_records, 2);
        assert_eq!(bare.n_without_units, 2);
        assert_eq!(bare.summary.as_ref().expect("a median").n, 2);

        let notes = analysis.notes.join("\n");
        assert!(
            !notes.contains("carry neither a value nor units"),
            "{notes}"
        );
        assert!(
            notes.contains("values ChEMBL records without units"),
            "{notes}"
        );
    }

    /// The mark says the median is biased towards potency, which holds only
    /// when the records left out gave no measurable number at all.
    #[test]
    fn a_median_left_short_by_duplicates_is_not_called_biased() {
        let duplicate = |id: i64, value: f64| {
            with(
                record(id, "CHEMBL1862", "B", "IC50", "=", Some(value)),
                |r| r.potential_duplicate = true,
            )
        };
        let records = vec![
            record(1, "CHEMBL1862", "B", "IC50", "=", Some(10.0)),
            duplicate(2, 11.0),
            duplicate(3, 12.0),
            duplicate(4, 13.0),
        ];
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
        let group = &analysis.groups[0];
        assert_eq!(group.summary.as_ref().expect("a median").n, 1);
        assert_eq!(group.n_records, 4);
        assert!(
            !group.median_is_from_a_minority(),
            "the other records carry numbers: nothing says the median reads potent"
        );
        assert!(
            !analysis.notes.join("\n").contains("biased towards potency"),
            "{:?}",
            analysis.notes
        );
    }

    #[test]
    fn an_even_number_of_assays_takes_the_lower_middle_confidence_score() {
        // Not 9: a score is a rank, and the summary never reads better than
        // the assays behind it.
        let two = ConfidenceSummary::from_scores(&[4, 9], 0);
        assert_eq!((two.lowest, two.median), (Some(4), Some(4)));

        let four = ConfidenceSummary::from_scores(&[9, 8, 4, 9], 0);
        assert_eq!((four.lowest, four.median), (Some(4), Some(8)));

        let three = ConfidenceSummary::from_scores(&[9, 4, 8], 0);
        assert_eq!((three.lowest, three.median), (Some(4), Some(8)));
    }

    #[test]
    fn a_type_chembl_may_spell_differently_is_pointed_out_when_nothing_comes_back() {
        let unknown = Filters {
            activity_types: vec!["residual activity".to_string()],
            ..Filters::default()
        };
        let notes = analyse(&[], "CHEMBL941", &kinds(), &unknown)
            .notes
            .join("\n");
        assert!(
            notes.contains("ChEMBL matches a measurement type's spelling exactly"),
            "{notes}"
        );

        // A type whose spelling is known gives no such excuse.
        let known = Filters {
            activity_types: vec!["gi50".to_string()],
            ..Filters::default()
        };
        let notes = analyse(&[], "CHEMBL941", &kinds(), &known).notes.join("\n");
        assert!(!notes.contains("spelling exactly"), "{notes}");
    }

    #[test]
    fn chembls_own_pchembl_is_reported_and_never_computed() {
        let with_pchembl = |id: i64, value: f64, pchembl: Option<f64>| {
            with(
                record(id, "CHEMBL1862", "B", "IC50", "=", Some(value)),
                |r| r.pchembl_value = pchembl,
            )
        };
        let records = vec![
            with_pchembl(1, 10.0, Some(8.0)),
            with_pchembl(2, 20.0, Some(7.7)),
            // ChEMBL gives none for this one; nothing is filled in.
            with_pchembl(3, 30.0, None),
            // Excluded from the median, so excluded from the pChEMBL too.
            with(
                record(4, "CHEMBL1862", "B", "IC50", "=", Some(10_000.0)),
                |r| {
                    r.potential_duplicate = true;
                    r.pchembl_value = Some(5.0);
                },
            ),
        ];
        let group = &analyse(&records, "CHEMBL941", &kinds(), &Filters::default()).groups[0];
        assert_eq!(group.n_pchembl, 2);
        assert_eq!(group.median_pchembl, Some(7.85));

        let none = &analyse(
            &[with_pchembl(4, 10.0, None)],
            "CHEMBL941",
            &kinds(),
            &Filters::default(),
        )
        .groups[0];
        assert_eq!(none.n_pchembl, 0);
        assert_eq!(none.median_pchembl, None);
    }

    #[test]
    fn km_is_never_ranked_with_the_binding_constants() {
        assert!(type_rank("Ki") < type_rank("IC50"));
        assert!(type_rank("Kd") < type_rank("IC50"));
        assert!(type_rank("Km") > type_rank("IC50"));
        assert!(type_rank("Km") > type_rank("Potency"));
    }

    #[test]
    fn a_confidence_summary_reports_the_lowest_and_the_unknown() {
        let summary = ConfidenceSummary::from_scores(&[9, 4, 1], 2);
        assert_eq!(summary.lowest, Some(1));
        assert_eq!(summary.median, Some(4));
        assert_eq!(summary.n_assays, 3);
        assert_eq!(summary.n_unknown, 2, "unknown is not a low score");
        assert_eq!(summary.describe(), "ChEMBL confidence 1-4 of 9");

        let unknown = ConfidenceSummary::from_scores(&[], 3);
        assert_eq!(unknown.lowest, None);
        assert_eq!(unknown.describe(), "ChEMBL confidence not known");
    }

    fn record(
        id: i64,
        target: &str,
        assay: &str,
        standard_type: &str,
        relation: &str,
        value: Option<f64>,
    ) -> ActivityRecord {
        let mut record =
            ActivityRecord::new(id, "CHEMBL941", self::target(target, target), standard_type);
        record.assay_chembl_id = Some("CHEMBL1".to_string());
        record.assay_type = AssayType::from_code(assay);
        record.relation = Relation::parse(Some(relation));
        record.value = value;
        record.units = Some("nM".to_string());
        record.document_chembl_id = Some(format!("DOC{id}"));
        record.document_year = Some(2003);
        record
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
        let mutant = |id, variant: &str, value| {
            with(record(id, "CHEMBL1862", "B", "Kd", "=", Some(value)), |r| {
                r.assay_variant_mutation = Some(variant.to_string());
                r.assay_variant_accession = Some("P00519".to_string());
            })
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
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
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
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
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
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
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
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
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
        let mut types: Vec<String> = analyse(&records, "CHEMBL941", &kinds(), &all)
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
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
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
            &kinds(),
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
            &kinds(),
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
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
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

        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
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

        let default = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
        let group = &default.groups[0];
        assert_eq!(group.n_exact, 2, "the record is still counted");
        assert_eq!(group.n_validity_flagged, 1);
        assert_eq!(group.summary.as_ref().map(|s| s.n), Some(1));

        let included = analyse(
            &records,
            "CHEMBL941",
            &kinds(),
            &Filters {
                include_validity_flagged: true,
                ..Filters::default()
            },
        );
        assert_eq!(included.groups[0].summary.as_ref().map(|s| s.n), Some(2));
    }

    #[test]
    fn potential_duplicates_are_left_out_by_default_and_counted() {
        let duplicate = with(
            record(2, "CHEMBL1862", "B", "Ki", "=", Some(1_000.0)),
            |r| r.potential_duplicate = true,
        );
        let records = vec![
            record(1, "CHEMBL1862", "B", "Ki", "=", Some(10.0)),
            duplicate,
        ];
        let default = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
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
        let included = analyse(&records, "CHEMBL941", &kinds(), &included);
        assert_eq!(included.groups[0].summary.as_ref().map(|s| s.n), Some(2));
    }

    #[test]
    fn a_row_without_a_median_says_why() {
        let duplicate = |id| {
            with(record(id, "CHEMBL1862", "B", "Ki", "=", Some(10.0)), |r| {
                r.potential_duplicate = true
            })
        };
        let flagged = |id| {
            with(record(id, "CHEMBL1862", "B", "Ki", "=", Some(10.0)), |r| {
                r.data_validity_comment = Some("Outside typical range".to_string())
            })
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
            let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
            let group = &analysis.groups[0];
            assert!(group.summary.is_none());
            assert_eq!(group.no_summary_because, Some(why));
        }
        let analysis = analyse(
            &[record(1, "CHEMBL1862", "B", "Ki", "=", Some(10.0))],
            "CHEMBL941",
            &kinds(),
            &Filters::default(),
        );
        assert_eq!(analysis.groups[0].no_summary_because, None);
    }

    fn summary_of(standard_type: &str, units: Option<&str>, values: &[f64]) -> ValueSummary {
        let records: Vec<ActivityRecord> = values
            .iter()
            .zip(1..)
            .map(|(value, id)| {
                with(
                    record(id, "CHEMBL1862", "B", standard_type, "=", Some(*value)),
                    |r| r.units = units.map(str::to_string),
                )
            })
            .collect();
        let all = Filters {
            activity_types: Vec::new(),
            ..Filters::default()
        };
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &all);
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
            analyse(&records, "CHEMBL941", &kinds(), &Filters::default())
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
        let form = |id, molecule: &str| {
            with(record(id, "CHEMBL1862", "B", "Ki", "=", Some(10.0)), |r| {
                r.molecule_chembl_id = molecule.to_string()
            })
        };
        // The blank one does not say which form it was, so it is not claimed.
        let records = vec![form(1, "CHEMBL941"), form(2, "CHEMBL1642"), form(3, "")];
        let count = |compound: &str| {
            analyse(&records, compound, &kinds(), &Filters::default()).groups[0].n_other_form
        };
        assert_eq!(count("CHEMBL941"), 1);
        assert_eq!(count("CHEMBL1642"), 1);
    }

    #[test]
    fn rows_are_sorted_by_the_n_they_show() {
        let duplicate = |id| {
            with(record(id, "CHEMBL1", "B", "Ki", "=", Some(5.0)), |r| {
                r.potential_duplicate = true
            })
        };
        let records = [
            // Three exact values, but only one of them is in the median.
            duplicate(1),
            duplicate(2),
            record(3, "CHEMBL1", "B", "Ki", "=", Some(5.0)),
            record(4, "CHEMBL2", "B", "Ki", "=", Some(50.0)),
            record(5, "CHEMBL2", "B", "Ki", "=", Some(60.0)),
        ];
        let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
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
            &kinds(),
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
