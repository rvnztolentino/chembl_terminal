//! The plain types this crate hands out. They know nothing about HTTP; the
//! `raw` module parses ChEMBL responses into them.

use std::fmt;

use serde::{Deserialize, Serialize};

/// A compound (ChEMBL calls it a molecule).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct Compound {
    pub chembl_id: String,
    pub pref_name: Option<String>,
    pub molecule_type: Option<String>,
    /// ChEMBL `max_phase`. Reported as a string such as `"4.0"` by the API.
    pub max_phase: Option<f64>,
    /// Parent of a salt/mixture, when ChEMBL records a hierarchy.
    pub parent_chembl_id: Option<String>,
    /// The structure as ChEMBL's canonical SMILES. `None` when ChEMBL has no
    /// structure for it, as for an antibody.
    pub canonical_smiles: Option<String>,
    pub properties: CompoundProperties,
}

impl Compound {
    /// Build one from its ID, for a caller keeping its own copy. Everything
    /// else starts empty and is assigned afterwards; a struct literal is not
    /// possible outside this crate, since ChEMBL fields may be added.
    pub fn new(chembl_id: impl Into<String>) -> Self {
        Self {
            chembl_id: chembl_id.into(),
            pref_name: None,
            molecule_type: None,
            max_phase: None,
            parent_chembl_id: None,
            canonical_smiles: None,
            properties: CompoundProperties::default(),
        }
    }

    /// Name to show a human, falling back to the ChEMBL ID.
    pub fn display_name(&self) -> &str {
        match self.pref_name.as_deref() {
            Some(name) if !name.is_empty() => name,
            _ => &self.chembl_id,
        }
    }

    /// The ID to query for the activities of every form of this compound: the
    /// parent, when this one is a salt of something else. ChEMBL records each
    /// activity against the form that was tested.
    pub fn activity_source_id(&self) -> &str {
        match self.parent_chembl_id.as_deref() {
            Some(parent) if parent != self.chembl_id => parent,
            _ => &self.chembl_id,
        }
    }
}

/// Calculated physicochemical properties. Every field is optional because
/// ChEMBL leaves them out for biotherapeutics and sparsely curated entries.
/// To build one, start from `CompoundProperties::default()` and assign.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct CompoundProperties {
    pub full_molformula: Option<String>,
    pub full_mwt: Option<f64>,
    pub alogp: Option<f64>,
    pub psa: Option<f64>,
    pub hba: Option<i64>,
    pub hbd: Option<i64>,
    pub aromatic_rings: Option<i64>,
    pub num_ro5_violations: Option<i64>,
}

impl CompoundProperties {
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }
}

/// The target of an assay: a protein, a cell line, an organism, and so on.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[non_exhaustive]
pub struct TargetRef {
    pub chembl_id: String,
    pub pref_name: Option<String>,
    /// `None` means ChEMBL records no organism for this target, which is
    /// reported as unknown and never guessed.
    pub organism: Option<String>,
}

impl TargetRef {
    /// Build one from its ID, for a caller keeping its own copy. The name and
    /// organism start as `None`, meaning not recorded, and are assigned
    /// afterwards.
    pub fn new(chembl_id: impl Into<String>) -> Self {
        Self {
            chembl_id: chembl_id.into(),
            pref_name: None,
            organism: None,
        }
    }

    pub fn display_name(&self) -> &str {
        match self.pref_name.as_deref() {
            Some(name) if !name.is_empty() => name,
            _ => &self.chembl_id,
        }
    }

    pub fn organism_label(&self) -> &str {
        self.organism.as_deref().unwrap_or("unknown")
    }
}

/// One protein making up a target, as ChEMBL's `target_components` lists it.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[non_exhaustive]
pub struct TargetProtein {
    /// UniProt accession, e.g. `P00519`.
    pub accession: String,
    /// ChEMBL's own description, usually the protein name.
    pub description: Option<String>,
    /// How it relates to the target, e.g. `SINGLE PROTEIN`, `FUSION PROTEIN`.
    pub relationship: Option<String>,
}

impl TargetProtein {
    /// Build one from its UniProt accession, for a caller keeping its own
    /// copy. The description and relationship are assigned afterwards.
    pub fn new(accession: impl Into<String>) -> Self {
        Self {
            accession: accession.into(),
            description: None,
            relationship: None,
        }
    }
}

/// A target with the proteins behind it.
///
/// A cell line or an organism has no protein components, which is reported as
/// an empty list rather than guessed at.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct TargetDetail {
    pub target: TargetRef,
    /// `SINGLE PROTEIN`, `CELL-LINE`, `CHIMERIC PROTEIN`, ...
    pub target_type: Option<String>,
    pub proteins: Vec<TargetProtein>,
}

impl TargetDetail {
    /// Build one from its target, for a caller keeping its own copy. The type
    /// starts as not recorded and the protein list empty; both are assigned
    /// afterwards.
    pub fn new(target: TargetRef) -> Self {
        Self {
            target,
            target_type: None,
            proteins: Vec::new(),
        }
    }
}

/// A target with the `target_type` ChEMBL gives it.
///
/// The type is the difference between a measurement against one protein and a
/// readout on whole cells, which are not the same kind of evidence. It is the
/// string ChEMBL uses, such as `SINGLE PROTEIN`, `CELL-LINE` or `UNCHECKED`;
/// `None` means ChEMBL reported none.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct TargetSummary {
    pub target: TargetRef,
    pub target_type: Option<String>,
}

/// What ChEMBL says about how firmly an assay is tied to its target.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct AssayInfo {
    pub assay_chembl_id: String,
    /// ChEMBL's confidence score, 0 to 9. Higher means the activity is more
    /// firmly tied to the named target; 9 is a single protein.
    pub confidence_score: Option<i64>,
    /// ChEMBL's own wording for that score.
    pub confidence_description: Option<String>,
    /// BioAssay Ontology format, such as `protein format` or
    /// `cell-based format`.
    pub bao_label: Option<String>,
}

impl AssayInfo {
    /// Build one from stored fields, for a caller keeping its own copy.
    pub fn new(
        assay_chembl_id: impl Into<String>,
        confidence_score: Option<i64>,
        confidence_description: Option<String>,
        bao_label: Option<String>,
    ) -> Self {
        Self {
            assay_chembl_id: assay_chembl_id.into(),
            confidence_score,
            confidence_description,
            bao_label,
        }
    }
}

/// ChEMBL assay type. Measurements from different assay types are not
/// comparable and should not be pooled.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum AssayType {
    Binding,
    Functional,
    Admet,
    Toxicity,
    Physicochemical,
    Unassigned,
    /// A code ChEMBL introduced after this crate was written.
    Other(String),
}

impl AssayType {
    /// Parse a ChEMBL single-letter assay type code.
    pub fn from_code(code: &str) -> Self {
        match code.trim().to_ascii_uppercase().as_str() {
            "B" => Self::Binding,
            "F" => Self::Functional,
            "A" => Self::Admet,
            "T" => Self::Toxicity,
            "P" => Self::Physicochemical,
            "U" => Self::Unassigned,
            other => Self::Other(other.to_string()),
        }
    }

    pub fn code(&self) -> &str {
        match self {
            Self::Binding => "B",
            Self::Functional => "F",
            Self::Admet => "A",
            Self::Toxicity => "T",
            Self::Physicochemical => "P",
            Self::Unassigned => "U",
            Self::Other(code) => code,
        }
    }

    pub fn label(&self) -> &str {
        match self {
            Self::Binding => "binding",
            Self::Functional => "functional",
            Self::Admet => "ADMET",
            Self::Toxicity => "toxicity",
            Self::Physicochemical => "physicochemical",
            Self::Unassigned => "unassigned",
            Self::Other(code) => code,
        }
    }
}

impl fmt::Display for AssayType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} ({})", self.code(), self.label())
    }
}

/// The relation between the reported value and the true one.
///
/// Censored records (`>`, `>=`, `<`, `<=`) are bounds, not exact numbers, and
/// must not be averaged as if they were.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum Relation {
    Exact,
    Greater,
    GreaterOrEqual,
    Less,
    LessOrEqual,
    Approximate,
    /// ChEMBL records no relation for this activity.
    Unknown,
    Other(String),
}

impl Relation {
    pub fn parse(raw: Option<&str>) -> Self {
        match raw.map(str::trim) {
            None | Some("") => Self::Unknown,
            Some("=") => Self::Exact,
            Some(">") => Self::Greater,
            Some(">=") => Self::GreaterOrEqual,
            Some("<") => Self::Less,
            Some("<=") => Self::LessOrEqual,
            Some("~") => Self::Approximate,
            Some(other) => Self::Other(other.to_string()),
        }
    }

    pub fn symbol(&self) -> &str {
        match self {
            Self::Exact => "=",
            Self::Greater => ">",
            Self::GreaterOrEqual => ">=",
            Self::Less => "<",
            Self::LessOrEqual => "<=",
            Self::Approximate => "~",
            Self::Unknown => "?",
            Self::Other(raw) => raw,
        }
    }

    /// Only `=` values may enter a summary statistic.
    pub fn is_exact(&self) -> bool {
        matches!(self, Self::Exact)
    }

    /// A bound rather than a measurement.
    pub fn is_censored(&self) -> bool {
        matches!(
            self,
            Self::Greater | Self::GreaterOrEqual | Self::Less | Self::LessOrEqual
        )
    }
}

impl fmt::Display for Relation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.symbol())
    }
}

/// One curated activity measurement: one compound, one target, one assay.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct ActivityRecord {
    pub activity_id: i64,
    /// The form that was tested, which may be a salt of the parent. Empty when
    /// ChEMBL does not say.
    pub molecule_chembl_id: String,
    pub parent_molecule_chembl_id: Option<String>,
    pub assay_chembl_id: Option<String>,
    /// [`AssayType::Unassigned`] is ChEMBL's own code `U`. A record built
    /// with [`ActivityRecord::new`] holds an empty [`AssayType::Other`] until
    /// this is assigned.
    pub assay_type: AssayType,
    /// Mutant form used in the assay, e.g. `T315I`.
    pub assay_variant_mutation: Option<String>,
    /// UniProt accession the mutation is numbered against, when ChEMBL
    /// records one. `None` next to a mutation means ChEMBL does not say which
    /// protein was mutated.
    pub assay_variant_accession: Option<String>,
    pub target: TargetRef,
    /// `Ki`, `Kd`, `IC50`, `EC50`, ... never merged with one another.
    pub standard_type: String,
    pub relation: Relation,
    /// `None` when ChEMBL reports no numeric value (often a text result such
    /// as "Not active"). Never interpolated.
    pub value: Option<f64>,
    pub units: Option<String>,
    pub upper_value: Option<f64>,
    pub text_value: Option<String>,
    pub pchembl_value: Option<f64>,
    /// ChEMBL's own curation warning, e.g. "Outside typical range".
    pub data_validity_comment: Option<String>,
    pub potential_duplicate: bool,
    pub activity_comment: Option<String>,
    pub document_chembl_id: Option<String>,
    pub document_year: Option<i64>,
}

impl ActivityRecord {
    /// Build one from the fields a measurement cannot be without, for a
    /// caller keeping its own copy. Everything else starts as not recorded
    /// and is assigned afterwards:
    ///
    /// ```
    /// use chembl_api::{ActivityRecord, AssayType, Relation, TargetRef};
    ///
    /// let target = TargetRef::new("CHEMBL1862");
    /// let mut record = ActivityRecord::new(1, "CHEMBL941", target, "IC50");
    /// assert!(!record.has_exact_value());
    ///
    /// record.assay_type = AssayType::Binding;
    /// record.relation = Relation::Exact;
    /// record.value = Some(40.0);
    /// record.units = Some("nM".to_string());
    /// assert!(record.has_exact_value());
    /// ```
    ///
    /// The assay type starts as an empty [`AssayType::Other`] rather than
    /// [`AssayType::Unassigned`], which is a statement ChEMBL makes.
    pub fn new(
        activity_id: i64,
        molecule_chembl_id: impl Into<String>,
        target: TargetRef,
        standard_type: impl Into<String>,
    ) -> Self {
        Self {
            activity_id,
            molecule_chembl_id: molecule_chembl_id.into(),
            parent_molecule_chembl_id: None,
            assay_chembl_id: None,
            assay_type: AssayType::Other(String::new()),
            assay_variant_mutation: None,
            assay_variant_accession: None,
            target,
            standard_type: standard_type.into(),
            relation: Relation::Unknown,
            value: None,
            units: None,
            upper_value: None,
            text_value: None,
            pchembl_value: None,
            data_validity_comment: None,
            potential_duplicate: false,
            activity_comment: None,
            document_chembl_id: None,
            document_year: None,
        }
    }

    /// True when this record carries a number that may be summarised.
    pub fn has_exact_value(&self) -> bool {
        self.relation.is_exact() && self.value.is_some()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn relation_parsing_keeps_missing_and_censored_apart() {
        assert_eq!(Relation::parse(Some("=")), Relation::Exact);
        assert_eq!(Relation::parse(None), Relation::Unknown);
        assert!(Relation::parse(Some(">")).is_censored());
        assert!(Relation::parse(Some("<=")).is_censored());
        assert!(!Relation::parse(None).is_censored());
        assert!(!Relation::parse(None).is_exact());
        assert_eq!(
            Relation::parse(Some("<<")),
            Relation::Other("<<".to_string())
        );
    }

    #[test]
    fn assay_type_round_trips_known_codes() {
        for code in ["B", "F", "A", "T", "P", "U"] {
            assert_eq!(AssayType::from_code(code).code(), code);
        }
        assert_eq!(AssayType::from_code("z").code(), "Z");
    }

    #[test]
    fn a_new_record_claims_nothing_chembl_did_not_say() {
        let record = ActivityRecord::new(1, "CHEMBL941", TargetRef::new("CHEMBL1862"), "IC50");
        // `U` is a code ChEMBL assigns, not the absence of one.
        assert_ne!(record.assay_type, AssayType::Unassigned);
        assert_eq!(record.assay_type, AssayType::from_code(""));
        assert_eq!(record.relation, Relation::parse(None));
        assert!(!record.has_exact_value() && !record.potential_duplicate);
        assert_eq!(record.target.organism_label(), "unknown");

        // Everything but the four required fields is absent, not filled in.
        let json = serde_json::to_value(&record).expect("json");
        let set: Vec<&str> = json
            .as_object()
            .expect("an object")
            .iter()
            .filter(|(_, value)| !value.is_null())
            .map(|(name, _)| name.as_str())
            .collect();
        for name in &set {
            assert!(
                [
                    "activity_id",
                    "molecule_chembl_id",
                    "target",
                    "standard_type",
                    "assay_type",
                    "relation",
                    "potential_duplicate"
                ]
                .contains(name),
                "{name} is set"
            );
        }
    }

    #[test]
    fn every_form_of_a_salt_is_found_through_its_parent() {
        let compound = Compound {
            chembl_id: "CHEMBL1642".to_string(),
            pref_name: Some("IMATINIB MESYLATE".to_string()),
            molecule_type: None,
            max_phase: None,
            parent_chembl_id: Some("CHEMBL941".to_string()),
            canonical_smiles: None,
            properties: CompoundProperties::default(),
        };
        assert_eq!(compound.activity_source_id(), "CHEMBL941");
    }
}
