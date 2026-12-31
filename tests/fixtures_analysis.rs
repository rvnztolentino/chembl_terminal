//! Analysis of a real page of ChEMBL records, captured in
//! `crates/chembl_api/tests/fixtures/`.

#[path = "../crates/chembl_api/tests/support/mod.rs"]
mod support;

use chembl_api::raw::{RawActivity, RawActivityList};
use chembl_api::{ActivityRecord, AssayType};
use chembl_terminal::analysis::{CensoredPolicy, Filters, Section, TargetKinds, analyse};
use support::fixture;

/// The real page names targets of several types; the types themselves are
/// fetched separately, so an analysis of the page alone knows none.
fn kinds() -> TargetKinds {
    TargetKinds::default()
}

fn parsed_page() -> Vec<ActivityRecord> {
    let list: RawActivityList =
        serde_json::from_str(&fixture("activity_CHEMBL941_page.json")).expect("page parses");
    list.activities
        .into_iter()
        .filter_map(|raw| RawActivity::into_domain(raw).ok())
        .collect()
}

#[test]
fn real_data_is_never_pooled_across_type_assay_or_unit() {
    let records = parsed_page();
    let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());

    for group in &analysis.groups {
        let ids = &group.activity_ids;
        for id in ids {
            let record = records
                .iter()
                .find(|r| r.activity_id == *id)
                .expect("grouped record exists");
            assert_eq!(record.standard_type, group.key.standard_type);
            assert_eq!(record.assay_type, group.key.assay_type);
            if record.units == group.key.units {
                // The usual case: same unit as the row.
            } else {
                // The only records folded across units are those with no
                // unit and no value, which are counted, never summarised.
                assert_eq!(record.units, None, "activity {id}");
                assert_eq!(record.value, None, "activity {id}");
            }
            assert_eq!(record.target, group.key.target);
            assert_eq!(record.assay_variant_mutation, group.key.variant);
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
                    record.has_exact_value()
                        && record.data_validity_comment.is_none()
                        && !record.potential_duplicate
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
    // seven records without a mutant, all exact. ChEMBL marks the second 38 nM
    // as a potential duplicate, which leaves 38, 40, 98, 110, 470 and 1100.
    // Halfway between 98 and 110 on a log scale is 103.8; range 38-1100.
    // The two mutant records (T315I, T315N) are bounds, in rows of their own.
    let records = parsed_page();
    let analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
    let group = analysis
        .groups
        .iter()
        .find(|g| {
            g.key.target.chembl_id == "CHEMBL1862"
                && g.key.variant.is_none()
                && g.key.assay_type == AssayType::Binding
                && g.key.standard_type == "IC50"
        })
        .expect("ABL1 binding IC50 group");

    assert_eq!(group.n_records, 7);
    let summary = group.summary.as_ref().expect("summary");
    assert_eq!(group.n_potential_duplicate, 1);
    assert_eq!(summary.n, 6);
    assert!((summary.median - 103.827_7).abs() < 1e-3, "{summary:?}");
    assert_eq!(summary.min, 38.0);
    assert_eq!(summary.max, 1100.0);
    assert!(summary.has_spread());
    assert_eq!(group.key.units.as_deref(), Some("nM"));
}

#[test]
fn each_abl1_mutant_keeps_its_own_kd() {
    // Read by hand from the fixture. Pooled, these seven gave a "median" of
    // 44 nM, which is only the Y253F value.
    let analysis = analyse(&parsed_page(), "CHEMBL941", &kinds(), &Filters::default());
    let mut found: Vec<(Option<&str>, usize, f64)> = analysis
        .groups
        .iter()
        .filter(|g| g.key.target.chembl_id == "CHEMBL1862" && g.key.standard_type == "Kd")
        .filter_map(|g| {
            let summary = g.summary.as_ref()?;
            Some((g.key.variant.as_deref(), summary.n, summary.median))
        })
        .collect();
    found.sort_by_key(|(variant, ..)| *variant);
    assert_eq!(
        found,
        [
            (None, 1, 2.2),
            (Some("E255K"), 1, 110.0),
            (Some("H396P"), 1, 62.0),
            (Some("M351T"), 1, 14.0),
            (Some("Q252H"), 1, 24.0),
            (Some("T315I"), 1, 6200.0),
            (Some("Y253F"), 1, 44.0),
        ]
    );
}

#[test]
fn censored_records_in_real_data_stay_out_of_summaries() {
    let records = parsed_page();
    let censored_total = records.iter().filter(|r| r.relation.is_censored()).count();
    assert!(censored_total > 0, "the fixture must contain censored rows");

    let flagged = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
    let summarised: usize = flagged
        .groups
        .iter()
        .filter_map(|g| g.summary.as_ref())
        .map(|s| s.n)
        .sum();
    let exact_unflagged = records
        .iter()
        .filter(|r| r.has_exact_value() && r.data_validity_comment.is_none())
        .filter(|r| !r.potential_duplicate)
        .count();
    assert_eq!(
        summarised, exact_unflagged,
        "only exact, unflagged, unrepeated values may be summarised"
    );

    let dropped = analyse(
        &records,
        "CHEMBL941",
        &kinds(),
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
        "CHEMBL941",
        &kinds(),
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

/// ChEMBL's own `target_type` for every target in the page, captured beside it.
fn real_kinds() -> TargetKinds {
    let saved: serde_json::Value =
        serde_json::from_str(&fixture("target_batch.json")).expect("fixture parses");
    let mut kinds = TargetKinds::default();
    for target in saved["targets"].as_array().expect("a list") {
        kinds.insert(
            target["target_chembl_id"].as_str().expect("an id"),
            target["target_type"].as_str(),
        );
    }
    kinds
}

#[test]
fn real_targets_are_sectioned_so_proteins_come_before_cells() {
    let records = parsed_page();
    let analysis = analyse(&records, "CHEMBL941", &real_kinds(), &Filters::default());

    let sections: Vec<Section> = analysis.groups.iter().map(|group| group.section).collect();
    let mut sorted = sections.clone();
    sorted.sort();
    assert_eq!(sections, sorted, "sections are never interleaved");
    assert!(
        sections.contains(&Section::Proteins) && sections.contains(&Section::Phenotypic),
        "the real page holds both"
    );
    assert!(
        !sections.contains(&Section::UnknownType),
        "every target in the page has a captured type"
    );

    let first_cell = sections
        .iter()
        .position(|section| *section == Section::Phenotypic)
        .expect("a cell row");
    let last_protein = sections
        .iter()
        .rposition(|section| *section == Section::Proteins)
        .expect("a protein row");
    assert!(last_protein < first_cell, "proteins come first");

    // K562 is a cell line, however many records it has.
    let k562 = analysis
        .groups
        .iter()
        .find(|group| group.key.target.chembl_id == "CHEMBL385")
        .expect("K562 is in the page");
    assert_eq!(k562.section, Section::Phenotypic);
    assert!(!k562.target_kind.is_one_protein());

    let abl1 = analysis
        .groups
        .iter()
        .find(|group| group.key.target.chembl_id == "CHEMBL1862")
        .expect("ABL1 is in the page");
    assert_eq!(abl1.section, Section::Proteins);
    assert!(abl1.target_kind.is_one_protein());

    // A target's own rows stay together, Ki and Kd before IC50.
    let abl1_rows: Vec<&str> = analysis
        .groups
        .iter()
        .filter(|group| group.key.target.chembl_id == "CHEMBL1862" && group.key.variant.is_none())
        .map(|group| group.key.standard_type.as_str())
        .collect();
    let binding = ["Ki", "Kd"];
    let last_binding = abl1_rows.iter().rposition(|kind| binding.contains(kind));
    let first_other = abl1_rows.iter().position(|kind| !binding.contains(kind));
    if let (Some(last), Some(first)) = (last_binding, first_other) {
        assert!(last < first, "{abl1_rows:?}");
    }
}
