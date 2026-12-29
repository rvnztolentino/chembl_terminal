//! Parsing tests against responses captured from the live ChEMBL API.
//!
//! Every file under `tests/fixtures/` was saved with curl from
//! `https://www.ebi.ac.uk/chembl/api/data` on 2026-12-29 (release ChEMBL_37).
//! The serde types were derived from these files, so these tests are the
//! contract: if ChEMBL changes a field, they fail.

mod support;

use chembl_terminal::analysis::{CensoredPolicy, Filters, analyse};
use chembl_terminal::api::raw::{
    RawActivity, RawActivityList, RawMolecule, RawMoleculeList, RawStatus, RawTarget,
};
use chembl_terminal::domain::{ActivityRecord, AssayType, Relation};
use support::fixture;

fn parsed_page() -> Vec<ActivityRecord> {
    let list: RawActivityList =
        serde_json::from_str(&fixture("activity_CHEMBL941_page.json")).expect("page parses");
    list.activities
        .into_iter()
        .filter_map(|raw| RawActivity::into_domain(raw).ok())
        .collect()
}

#[test]
fn status_reports_the_release() {
    let status: RawStatus = serde_json::from_str(&fixture("status.json")).expect("status parses");
    assert_eq!(status.chembl_db_version.as_deref(), Some("ChEMBL_37"));
    assert_eq!(status.status.as_deref(), Some("UP"));
    assert_eq!(status.chembl_release_date.as_deref(), Some("2026-05-01"));
    assert!(status.activities.unwrap_or(0) > 20_000_000);
}

#[test]
fn a_full_molecule_response_parses_including_fields_we_ignore() {
    // This fixture is the complete `/molecule/CHEMBL941.json` payload, molfile
    // and cross-references included.
    let molecule: RawMolecule =
        serde_json::from_str(&fixture("molecule_CHEMBL941.json")).expect("molecule parses");
    let compound = molecule.into_domain();

    assert_eq!(compound.chembl_id, "CHEMBL941");
    assert_eq!(compound.pref_name.as_deref(), Some("IMATINIB"));
    assert_eq!(compound.molecule_type.as_deref(), Some("Small molecule"));
    assert_eq!(compound.max_phase, Some(4.0));
    assert_eq!(compound.parent_chembl_id.as_deref(), Some("CHEMBL941"));
    assert_eq!(
        compound.properties.full_molformula.as_deref(),
        Some("C29H31N7O")
    );
    assert_eq!(compound.properties.full_mwt, Some(493.62));
    assert_eq!(compound.properties.alogp, Some(4.59));
    assert_eq!(compound.properties.hba, Some(7));
    assert_eq!(compound.properties.num_ro5_violations, Some(0));
}

#[test]
fn the_field_selected_molecule_response_parses_too() {
    let molecule: RawMolecule =
        serde_json::from_str(&fixture("molecule_CHEMBL941_only.json")).expect("molecule parses");
    let compound = molecule.into_domain();
    assert_eq!(compound.display_name(), "IMATINIB");
    assert_eq!(compound.properties.full_mwt, Some(493.62));
}

#[test]
fn name_and_synonym_searches_parse() {
    let by_name: RawMoleculeList =
        serde_json::from_str(&fixture("molecule_by_name_imatinib.json")).expect("list parses");
    assert_eq!(by_name.page_meta.total_count, Some(1));
    assert_eq!(by_name.molecules.len(), 1);
    assert_eq!(by_name.molecules[0].molecule_chembl_id, "CHEMBL941");

    let by_synonym: RawMoleculeList =
        serde_json::from_str(&fixture("molecule_by_synonym_gleevec.json")).expect("list parses");
    let ids: Vec<String> = by_synonym
        .molecules
        .iter()
        .map(|m| m.molecule_chembl_id.clone())
        .collect();
    assert!(ids.contains(&"CHEMBL941".to_string()), "{ids:?}");
    assert!(ids.contains(&"CHEMBL1642".to_string()), "{ids:?}");

    // The mesylate salt points at the parent, which is where activities live.
    let salt = by_synonym
        .molecules
        .into_iter()
        .find(|m| m.molecule_chembl_id == "CHEMBL1642")
        .expect("salt present")
        .into_domain();
    assert_eq!(salt.activity_source_id(), "CHEMBL941");
}

#[test]
fn an_empty_search_is_empty_not_an_error() {
    let empty: RawMoleculeList =
        serde_json::from_str(&fixture("molecule_by_name_none.json")).expect("list parses");
    assert_eq!(empty.page_meta.total_count, Some(0));
    assert!(empty.molecules.is_empty());
}

#[test]
fn a_target_response_parses() {
    let target: RawTarget =
        serde_json::from_str(&fixture("target_CHEMBL1862.json")).expect("target parses");
    assert_eq!(target.target_chembl_id, "CHEMBL1862");
    assert_eq!(
        target.pref_name.as_deref(),
        Some("Tyrosine-protein kinase ABL1")
    );
    assert_eq!(target.organism.as_deref(), Some("Homo sapiens"));
    assert_eq!(target.target_type.as_deref(), Some("SINGLE PROTEIN"));
}

#[test]
fn a_single_activity_record_parses_field_for_field() {
    let list: RawActivityList =
        serde_json::from_str(&fixture("activity_CHEMBL941_full_record.json"))
            .expect("activity parses");
    assert_eq!(list.page_meta.total_count, Some(2696));

    let record = list
        .activities
        .into_iter()
        .next()
        .expect("one record")
        .into_domain()
        .expect("record is usable");

    assert_eq!(record.activity_id, 388_530);
    assert_eq!(record.molecule_chembl_id, "CHEMBL941");
    assert_eq!(record.standard_type, "IC50");
    assert_eq!(record.relation, Relation::Exact);
    assert_eq!(record.value, Some(40.0));
    assert_eq!(record.units.as_deref(), Some("nM"));
    assert_eq!(record.pchembl_value, Some(7.40));
    assert_eq!(record.assay_type, AssayType::Binding);
    assert_eq!(record.target.chembl_id, "CHEMBL2111414");
    assert_eq!(
        record.target.pref_name.as_deref(),
        Some("Tyrosine-protein kinase ABL")
    );
    assert_eq!(record.target.organism.as_deref(), Some("Homo sapiens"));
    assert_eq!(record.document_chembl_id.as_deref(), Some("CHEMBL1144977"));
    assert_eq!(record.document_year, Some(2003));
    assert!(!record.potential_duplicate);
    assert!(record.data_validity_comment.is_none());
}

#[test]
fn every_row_of_the_saved_page_is_usable() {
    let list: RawActivityList =
        serde_json::from_str(&fixture("activity_CHEMBL941_page.json")).expect("page parses");
    assert_eq!(list.activities.len(), 300);

    let total = list.activities.len();
    let records = parsed_page();
    assert_eq!(
        records.len(),
        total,
        "no row of a real ChEMBL page should be unparseable"
    );

    // The real page contains all four relation kinds this program distinguishes.
    assert!(records.iter().any(|r| r.relation == Relation::Exact));
    assert!(records.iter().any(|r| r.relation.is_censored()));
    assert!(records.iter().any(|r| r.relation == Relation::Unknown));
    assert!(records.iter().any(|r| r.value.is_none()));
    assert!(records.iter().any(|r| r.data_validity_comment.is_some()));
    assert!(records.iter().any(|r| r.potential_duplicate));
    assert!(records.iter().any(|r| r.assay_variant_mutation.is_some()));
    assert!(records.iter().any(|r| r.target.organism.is_none()));
}

#[test]
fn real_data_is_never_pooled_across_type_assay_or_unit() {
    let records = parsed_page();
    let analysis = analyse(&records, &Filters::default());

    for group in &analysis.groups {
        let ids = &group.activity_ids;
        for id in ids {
            let record = records
                .iter()
                .find(|r| r.activity_id == *id)
                .expect("grouped record exists");
            assert_eq!(
                record.standard_type.to_ascii_uppercase(),
                group.key.standard_type
            );
            assert_eq!(record.assay_type, group.key.assay_type);
            assert_eq!(record.units, group.key.units);
            assert_eq!(record.target, group.key.target);
        }
        // Every summary is computed from exact values only.
        if let Some(summary) = &group.summary {
            let exact_unflagged = ids
                .iter()
                .filter(|id| {
                    let record = records
                        .iter()
                        .find(|r| r.activity_id == **id)
                        .expect("record");
                    record.has_exact_value() && record.data_validity_comment.is_none()
                })
                .count();
            assert_eq!(
                summary.n, exact_unflagged,
                "n must be the exact-value count"
            );
            assert!(summary.min <= summary.median && summary.median <= summary.max);
            assert!(summary.q1 <= summary.median && summary.median <= summary.q3);
        }
    }
}

#[test]
fn the_abl1_binding_ic50_group_matches_a_hand_check() {
    // Hand-checked against the fixture: CHEMBL1862 / binding / IC50 / nM has
    // nine records, seven of them exact values, median 98 nM, range 38-1100.
    let records = parsed_page();
    let analysis = analyse(&records, &Filters::default());
    let group = analysis
        .groups
        .iter()
        .find(|g| {
            g.key.target.chembl_id == "CHEMBL1862"
                && g.key.assay_type == AssayType::Binding
                && g.key.standard_type == "IC50"
        })
        .expect("ABL1 binding IC50 group");

    assert_eq!(group.n_records, 9);
    let summary = group.summary.as_ref().expect("summary");
    assert_eq!(summary.n, 7);
    assert_eq!(summary.median, 98.0);
    assert_eq!(summary.min, 38.0);
    assert_eq!(summary.max, 1100.0);
    assert!(summary.has_spread());
    assert_eq!(group.key.units.as_deref(), Some("nM"));
}

#[test]
fn censored_records_in_real_data_stay_out_of_summaries() {
    let records = parsed_page();
    let censored_total = records.iter().filter(|r| r.relation.is_censored()).count();
    assert!(censored_total > 0, "the fixture must contain censored rows");

    let flagged = analyse(&records, &Filters::default());
    let summarised: usize = flagged
        .groups
        .iter()
        .filter_map(|g| g.summary.as_ref())
        .map(|s| s.n)
        .sum();
    let exact_unflagged = records
        .iter()
        .filter(|r| r.has_exact_value() && r.data_validity_comment.is_none())
        .count();
    assert_eq!(
        summarised, exact_unflagged,
        "only exact, unflagged values may be summarised"
    );

    let dropped = analyse(
        &records,
        &Filters {
            censored: CensoredPolicy::Drop,
            ..Filters::default()
        },
    );
    assert_eq!(dropped.counts.excluded_censored, censored_total);
    let summarised_after: usize = dropped
        .groups
        .iter()
        .filter_map(|g| g.summary.as_ref())
        .map(|s| s.n)
        .sum();
    assert_eq!(
        summarised, summarised_after,
        "dropping censored rows must not change any summary"
    );
}

#[test]
fn organism_filtering_on_real_data_reports_its_exclusions() {
    let records = parsed_page();
    let human = analyse(
        &records,
        &Filters {
            organism: Some("Homo sapiens".to_string()),
            ..Filters::default()
        },
    );
    assert!(human.counts.excluded_organism > 0);
    assert!(
        human
            .groups
            .iter()
            .all(|g| g.key.target.organism.as_deref() == Some("Homo sapiens"))
    );
    assert_eq!(
        human.counts.kept + human.counts.excluded_organism,
        records.len(),
        "nothing may vanish without being counted"
    );
}
