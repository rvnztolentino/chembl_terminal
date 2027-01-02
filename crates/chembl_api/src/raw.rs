//! Serde types mirroring the ChEMBL REST API exactly as it answers.
//!
//! Every field name and every nullability decision here was derived from real
//! responses saved in the repository under
//! `crates/chembl_api/tests/fixtures/`, not from documentation or memory.
//! ChEMBL returns decimal numbers as JSON strings (`"493.62"`, `"40.0"`) and
//! integers as JSON numbers, so numeric fields go through `de_opt_f64` /
//! `de_opt_i64`, which accept either.

use serde::de::{self, Unexpected};
use serde::{Deserialize, Deserializer};

use crate::domain::{
    ActivityRecord, AssayInfo, AssayType, Compound, CompoundProperties, Relation, TargetDetail,
    TargetProtein, TargetRef, TargetSummary,
};

/// `page_meta` block attached to every list response.
#[derive(Debug, Clone, Default, Deserialize)]
pub struct PageMeta {
    #[serde(default)]
    pub limit: Option<i64>,
    #[serde(default)]
    pub offset: Option<i64>,
    #[serde(default)]
    pub next: Option<String>,
    #[serde(default)]
    pub previous: Option<String>,
    #[serde(default)]
    pub total_count: Option<i64>,
}

/// `GET /status.json`
#[derive(Debug, Clone, Deserialize)]
pub struct RawStatus {
    #[serde(default)]
    pub chembl_db_version: Option<String>,
    #[serde(default)]
    pub chembl_release_date: Option<String>,
    #[serde(default)]
    pub status: Option<String>,
    #[serde(default, deserialize_with = "de_opt_i64")]
    pub activities: Option<i64>,
    #[serde(default, deserialize_with = "de_opt_i64")]
    pub targets: Option<i64>,
}

/// `GET /molecule.json?...`
#[derive(Debug, Clone, Deserialize)]
pub struct RawMoleculeList {
    #[serde(default)]
    pub molecules: Vec<RawMolecule>,
    #[serde(default)]
    pub page_meta: PageMeta,
}

/// `GET /molecule/CHEMBL941.json` and each element of `molecules`.
#[derive(Debug, Clone, Deserialize)]
pub struct RawMolecule {
    pub molecule_chembl_id: String,
    #[serde(default)]
    pub pref_name: Option<String>,
    #[serde(default)]
    pub molecule_type: Option<String>,
    #[serde(default, deserialize_with = "de_opt_f64")]
    pub max_phase: Option<f64>,
    #[serde(default)]
    pub molecule_hierarchy: Option<RawMoleculeHierarchy>,
    #[serde(default)]
    pub molecule_properties: Option<RawMoleculeProperties>,
    #[serde(default)]
    pub molecule_structures: Option<RawMoleculeStructures>,
}

/// Null for a molecule without a structure. The molfile and InChI sent along
/// are not read.
#[derive(Debug, Clone, Deserialize)]
pub struct RawMoleculeStructures {
    #[serde(default)]
    pub canonical_smiles: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct RawMoleculeHierarchy {
    #[serde(default)]
    pub molecule_chembl_id: Option<String>,
    #[serde(default)]
    pub parent_chembl_id: Option<String>,
    #[serde(default)]
    pub active_chembl_id: Option<String>,
}

#[derive(Debug, Clone, Default, Deserialize)]
pub struct RawMoleculeProperties {
    #[serde(default)]
    pub full_molformula: Option<String>,
    #[serde(default, deserialize_with = "de_opt_f64")]
    pub full_mwt: Option<f64>,
    #[serde(default, deserialize_with = "de_opt_f64")]
    pub alogp: Option<f64>,
    #[serde(default, deserialize_with = "de_opt_f64")]
    pub psa: Option<f64>,
    #[serde(default, deserialize_with = "de_opt_i64")]
    pub hba: Option<i64>,
    #[serde(default, deserialize_with = "de_opt_i64")]
    pub hbd: Option<i64>,
    #[serde(default, deserialize_with = "de_opt_i64")]
    pub aromatic_rings: Option<i64>,
    #[serde(default, deserialize_with = "de_opt_i64")]
    pub num_ro5_violations: Option<i64>,
}

/// `GET /activity.json?...`
#[derive(Debug, Clone, Deserialize)]
pub struct RawActivityList {
    #[serde(default)]
    pub activities: Vec<RawActivity>,
    #[serde(default)]
    pub page_meta: PageMeta,
}

#[derive(Debug, Clone, Deserialize)]
pub struct RawActivity {
    #[serde(default, deserialize_with = "de_opt_i64")]
    pub activity_id: Option<i64>,
    #[serde(default)]
    pub molecule_chembl_id: Option<String>,
    #[serde(default)]
    pub parent_molecule_chembl_id: Option<String>,
    #[serde(default)]
    pub assay_chembl_id: Option<String>,
    #[serde(default)]
    pub assay_type: Option<String>,
    #[serde(default)]
    pub assay_variant_mutation: Option<String>,
    #[serde(default)]
    pub assay_variant_accession: Option<String>,
    #[serde(default)]
    pub standard_type: Option<String>,
    #[serde(default)]
    pub standard_relation: Option<String>,
    #[serde(default, deserialize_with = "de_opt_f64")]
    pub standard_value: Option<f64>,
    #[serde(default)]
    pub standard_units: Option<String>,
    #[serde(default, deserialize_with = "de_opt_f64")]
    pub standard_upper_value: Option<f64>,
    #[serde(default)]
    pub standard_text_value: Option<String>,
    #[serde(default, deserialize_with = "de_opt_f64")]
    pub pchembl_value: Option<f64>,
    #[serde(default)]
    pub data_validity_comment: Option<String>,
    #[serde(default, deserialize_with = "de_opt_i64")]
    pub potential_duplicate: Option<i64>,
    #[serde(default)]
    pub activity_comment: Option<String>,
    #[serde(default)]
    pub target_chembl_id: Option<String>,
    #[serde(default)]
    pub target_pref_name: Option<String>,
    #[serde(default)]
    pub target_organism: Option<String>,
    #[serde(default)]
    pub document_chembl_id: Option<String>,
    #[serde(default, deserialize_with = "de_opt_i64")]
    pub document_year: Option<i64>,
}

/// `GET /target/CHEMBL1862.json`
#[derive(Debug, Clone, Deserialize)]
pub struct RawTarget {
    pub target_chembl_id: String,
    #[serde(default)]
    pub pref_name: Option<String>,
    #[serde(default)]
    pub organism: Option<String>,
    #[serde(default)]
    pub target_type: Option<String>,
    /// Absent when the request narrowed the fields with `only=`.
    #[serde(default)]
    pub target_components: Vec<RawTargetComponent>,
}

/// `GET /target.json?target_chembl_id__in=...`
#[derive(Debug, Clone, Deserialize)]
pub struct RawTargetList {
    #[serde(default)]
    pub targets: Vec<RawTarget>,
    #[serde(default)]
    pub page_meta: PageMeta,
}

/// `GET /assay.json?assay_chembl_id__in=...`
#[derive(Debug, Clone, Deserialize)]
pub struct RawAssayList {
    #[serde(default)]
    pub assays: Vec<RawAssay>,
    #[serde(default)]
    pub page_meta: PageMeta,
}

/// One assay, as far as the confidence fields go.
#[derive(Debug, Clone, Deserialize)]
pub struct RawAssay {
    pub assay_chembl_id: String,
    #[serde(default, deserialize_with = "de_opt_i64")]
    pub confidence_score: Option<i64>,
    #[serde(default)]
    pub confidence_description: Option<String>,
    #[serde(default)]
    pub bao_label: Option<String>,
}

impl RawAssay {
    pub fn into_domain(self) -> AssayInfo {
        let text = |value: Option<String>| value.filter(|text| !text.trim().is_empty());
        AssayInfo {
            assay_chembl_id: self.assay_chembl_id,
            // 0 to 9; anything else is not a score ChEMBL defines.
            confidence_score: self
                .confidence_score
                .filter(|score| (0..=9).contains(score)),
            confidence_description: text(self.confidence_description),
            bao_label: text(self.bao_label),
        }
    }
}

impl RawTarget {
    /// The target and its type, without the components.
    pub fn into_summary(self) -> TargetSummary {
        TargetSummary {
            target: TargetRef {
                chembl_id: self.target_chembl_id,
                pref_name: self.pref_name,
                organism: self.organism.filter(|o| !o.trim().is_empty()),
            },
            target_type: self.target_type.filter(|t| !t.trim().is_empty()),
        }
    }
}

/// One entry of a target's `target_components`.
#[derive(Debug, Clone, Deserialize)]
pub struct RawTargetComponent {
    #[serde(default)]
    pub accession: Option<String>,
    #[serde(default)]
    pub component_description: Option<String>,
    #[serde(default)]
    pub component_type: Option<String>,
    #[serde(default)]
    pub relationship: Option<String>,
}

impl RawTarget {
    pub fn into_detail(self) -> TargetDetail {
        let proteins = self
            .target_components
            .into_iter()
            .filter_map(|component| {
                let accession = component.accession?;
                if accession.trim().is_empty() {
                    return None;
                }
                Some(TargetProtein {
                    accession,
                    description: component
                        .component_description
                        .filter(|text| !text.trim().is_empty()),
                    relationship: component
                        .relationship
                        .filter(|text| !text.trim().is_empty()),
                })
            })
            .collect();
        TargetDetail {
            target: TargetRef {
                chembl_id: self.target_chembl_id,
                pref_name: self.pref_name,
                organism: self.organism.filter(|o| !o.trim().is_empty()),
            },
            target_type: self.target_type.filter(|t| !t.trim().is_empty()),
            proteins,
        }
    }
}

/// Why a raw activity row could not become an [`ActivityRecord`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SkipReason {
    MissingActivityId,
    MissingStandardType,
    MissingTarget,
}

impl SkipReason {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::MissingActivityId => "no activity_id",
            Self::MissingStandardType => "no standard_type",
            Self::MissingTarget => "no target_chembl_id",
        }
    }
}

impl RawMolecule {
    pub fn into_domain(self) -> Compound {
        let properties = self
            .molecule_properties
            .map(|p| CompoundProperties {
                full_molformula: p.full_molformula,
                full_mwt: p.full_mwt,
                alogp: p.alogp,
                psa: p.psa,
                hba: p.hba,
                hbd: p.hbd,
                aromatic_rings: p.aromatic_rings,
                num_ro5_violations: p.num_ro5_violations,
            })
            .unwrap_or_default();

        let parent_chembl_id = self
            .molecule_hierarchy
            .as_ref()
            .and_then(|h| h.parent_chembl_id.clone())
            .filter(|parent| !parent.is_empty());

        let canonical_smiles = self
            .molecule_structures
            .and_then(|s| s.canonical_smiles)
            .filter(|smiles| !smiles.is_empty());

        Compound {
            chembl_id: self.molecule_chembl_id,
            pref_name: self.pref_name,
            molecule_type: self.molecule_type,
            max_phase: self.max_phase,
            parent_chembl_id,
            canonical_smiles,
            properties,
        }
    }
}

impl RawActivity {
    /// Convert to the domain type, or say why the row is unusable.
    ///
    /// Rows are never repaired or filled in: a row without the three fields a
    /// measurement needs is reported as skipped so the count can be shown.
    pub fn into_domain(self) -> Result<ActivityRecord, SkipReason> {
        let activity_id = self.activity_id.ok_or(SkipReason::MissingActivityId)?;
        let standard_type = self
            .standard_type
            .filter(|t| !t.trim().is_empty())
            .ok_or(SkipReason::MissingStandardType)?;
        let target_chembl_id = self
            .target_chembl_id
            .filter(|t| !t.trim().is_empty())
            .ok_or(SkipReason::MissingTarget)?;

        // The parent is not a substitute: it need not be the form tested.
        let molecule_chembl_id = self.molecule_chembl_id.unwrap_or_default();

        Ok(ActivityRecord {
            activity_id,
            molecule_chembl_id,
            parent_molecule_chembl_id: self.parent_molecule_chembl_id,
            assay_chembl_id: self.assay_chembl_id,
            assay_type: self
                .assay_type
                .as_deref()
                .map(AssayType::from_code)
                // Not `Unassigned`: that is a code ChEMBL assigns.
                .unwrap_or_else(|| AssayType::Other(String::new())),
            assay_variant_mutation: self.assay_variant_mutation,
            assay_variant_accession: self.assay_variant_accession,
            target: TargetRef {
                chembl_id: target_chembl_id,
                pref_name: self.target_pref_name,
                organism: self.target_organism.filter(|o| !o.trim().is_empty()),
            },
            standard_type,
            relation: Relation::parse(self.standard_relation.as_deref()),
            value: self.standard_value,
            units: self.standard_units.filter(|u| !u.trim().is_empty()),
            upper_value: self.standard_upper_value,
            text_value: self.standard_text_value,
            pchembl_value: self.pchembl_value,
            data_validity_comment: self.data_validity_comment,
            potential_duplicate: self.potential_duplicate.unwrap_or(0) != 0,
            activity_comment: self.activity_comment,
            document_chembl_id: self.document_chembl_id,
            document_year: self.document_year,
        })
    }
}

/// Accept a float, an integer, a numeric string or null.
fn de_opt_f64<'de, D: Deserializer<'de>>(deserializer: D) -> Result<Option<f64>, D::Error> {
    match Option::<serde_json::Value>::deserialize(deserializer)? {
        None | Some(serde_json::Value::Null) => Ok(None),
        Some(serde_json::Value::Number(n)) => Ok(n.as_f64()),
        Some(serde_json::Value::String(s)) => {
            let trimmed = s.trim();
            if trimmed.is_empty() {
                return Ok(None);
            }
            trimmed.parse::<f64>().map(Some).map_err(|_| {
                de::Error::invalid_value(Unexpected::Str(trimmed), &"a decimal number")
            })
        }
        Some(other) => Err(de::Error::invalid_type(
            value_kind(&other),
            &"a number, a numeric string or null",
        )),
    }
}

/// Accept an integer, a numeric string or null.
fn de_opt_i64<'de, D: Deserializer<'de>>(deserializer: D) -> Result<Option<i64>, D::Error> {
    match Option::<serde_json::Value>::deserialize(deserializer)? {
        None | Some(serde_json::Value::Null) => Ok(None),
        Some(serde_json::Value::Number(n)) => {
            Ok(n.as_i64().or_else(|| n.as_f64().map(|f| f as i64)))
        }
        Some(serde_json::Value::String(s)) => {
            let trimmed = s.trim();
            if trimmed.is_empty() {
                return Ok(None);
            }
            if let Ok(parsed) = trimmed.parse::<i64>() {
                return Ok(Some(parsed));
            }
            trimmed
                .parse::<f64>()
                .map(|f| Some(f as i64))
                .map_err(|_| de::Error::invalid_value(Unexpected::Str(trimmed), &"an integer"))
        }
        Some(other) => Err(de::Error::invalid_type(
            value_kind(&other),
            &"an integer, a numeric string or null",
        )),
    }
}

fn value_kind(value: &serde_json::Value) -> Unexpected<'_> {
    match value {
        serde_json::Value::Null => Unexpected::Unit,
        serde_json::Value::Bool(b) => Unexpected::Bool(*b),
        serde_json::Value::Number(_) => Unexpected::Other("number"),
        serde_json::Value::String(s) => Unexpected::Str(s),
        serde_json::Value::Array(_) => Unexpected::Seq,
        serde_json::Value::Object(_) => Unexpected::Map,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Debug, Deserialize)]
    struct Probe {
        #[serde(default, deserialize_with = "de_opt_f64")]
        f: Option<f64>,
        #[serde(default, deserialize_with = "de_opt_i64")]
        i: Option<i64>,
    }

    #[test]
    fn a_missing_assay_type_is_not_reported_as_unassigned() {
        let assay_type = |extra: &str| {
            let json = format!(
                r#"{{"activity_id": 1, "standard_type": "Ki", "target_chembl_id": "CHEMBL1"{extra}}}"#
            );
            let raw: RawActivity = serde_json::from_str(&json).expect("parse");
            raw.into_domain().expect("usable").assay_type
        };
        assert_eq!(assay_type(r#", "assay_type": "U""#), AssayType::Unassigned);
        for missing in ["", r#", "assay_type": null"#] {
            assert_eq!(assay_type(missing), AssayType::Other(String::new()));
        }
    }

    #[test]
    fn numbers_arrive_as_strings_or_numbers() {
        let p: Probe = serde_json::from_str(r#"{"f": "493.62", "i": 7}"#).expect("parse");
        assert_eq!(p.f, Some(493.62));
        assert_eq!(p.i, Some(7));

        let p: Probe = serde_json::from_str(r#"{"f": 1.5, "i": "2003"}"#).expect("parse");
        assert_eq!(p.f, Some(1.5));
        assert_eq!(p.i, Some(2003));

        let p: Probe = serde_json::from_str(r#"{"f": null, "i": null}"#).expect("parse");
        assert_eq!(p.f, None);
        assert_eq!(p.i, None);

        let p: Probe = serde_json::from_str("{}").expect("parse");
        assert_eq!(p.f, None);
        assert_eq!(p.i, None);
    }

    #[test]
    fn nonsense_numbers_are_an_error_not_a_zero() {
        let err = serde_json::from_str::<Probe>(r#"{"f": "about ten"}"#);
        assert!(err.is_err(), "a non-numeric string must not become 0.0");
    }

    #[test]
    fn rows_without_the_essentials_are_skipped_with_a_reason() {
        let raw: RawActivity =
            serde_json::from_str(r#"{"activity_id": 1, "target_chembl_id": "CHEMBL1"}"#)
                .expect("parse");
        assert_eq!(
            raw.into_domain().unwrap_err(),
            SkipReason::MissingStandardType
        );

        let raw: RawActivity =
            serde_json::from_str(r#"{"standard_type": "Ki", "target_chembl_id": "CHEMBL1"}"#)
                .expect("parse");
        assert_eq!(
            raw.into_domain().unwrap_err(),
            SkipReason::MissingActivityId
        );
    }
}
