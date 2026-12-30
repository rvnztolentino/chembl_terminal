//! Plain-text rendering of a [`Report`].

use std::fmt::Write as _;

use crate::analysis::{ActivityGroup, CensoredPolicy, Filters};
use crate::app::{DataSource, Report};
use crate::ui::RenderOptions;
use crate::util::{
    canonical_activity_type, format_age, format_property, format_utc, format_value, truncate,
};
use crate::{CITATION_DATABASE, LICENSE_NAME, LICENSE_URL};
use chembl_api::Compound;

/// Render the whole report as text.
pub fn render(report: &Report, options: &RenderOptions) -> String {
    let mut out = String::with_capacity(4_096);

    render_header(&mut out, &report.compound);
    render_provenance(&mut out, report);
    render_filters(&mut out, &report.analysis.filters);
    render_warnings(&mut out, report);
    render_groups(&mut out, report, options);
    render_notes(&mut out, report);
    if options.show_records {
        render_records(&mut out, report, options);
    }
    render_footer(&mut out, report);

    out
}

fn render_header(out: &mut String, compound: &Compound) {
    let _ = writeln!(
        out,
        "{}  ·  {}",
        compound.display_name(),
        compound.chembl_id
    );

    let mut facts: Vec<String> = Vec::new();
    if let Some(kind) = &compound.molecule_type {
        facts.push(kind.to_lowercase());
    }
    match compound.max_phase {
        Some(phase) => facts.push(format!("max phase {}", trim_phase(phase))),
        None => facts.push("max phase: not recorded".to_string()),
    }
    let properties = &compound.properties;
    if let Some(formula) = &properties.full_molformula {
        facts.push(formula.clone());
    }
    if let Some(mwt) = properties.full_mwt {
        facts.push(format!("MW {}", format_property(mwt)));
    }
    if let Some(alogp) = properties.alogp {
        facts.push(format!("ALogP {}", format_property(alogp)));
    }
    if let Some(psa) = properties.psa {
        facts.push(format!("TPSA {}", format_property(psa)));
    }
    if let Some(violations) = properties.num_ro5_violations {
        facts.push(format!("Ro5 violations {violations}"));
    }
    if properties.is_empty() {
        facts.push("no calculated properties in ChEMBL".to_string());
    }
    let _ = writeln!(out, "  {}", facts.join(" · "));
    out.push('\n');
}

fn render_provenance(out: &mut String, report: &Report) {
    let provenance = &report.provenance;
    let release = provenance
        .chembl_release
        .clone()
        .unwrap_or_else(|| "release not reported".to_string());
    let age = (crate::util::now_unix() - provenance.fetched_at).max(0);

    let _ = writeln!(
        out,
        "Source    {} · {} · fetched {} ({})",
        provenance.source.label(),
        release,
        format_utc(provenance.fetched_at),
        format_age(age)
    );

    let total = report
        .fetch
        .total_count
        .map(|t| t.to_string())
        .unwrap_or_else(|| "unknown".to_string());
    let _ = writeln!(
        out,
        "Records   {} in ChEMBL for this query · {} read · {} kept after filters · {} group(s), {} target(s)",
        total,
        report.fetch.retrieved,
        report.analysis.counts.kept,
        report.analysis.groups.len(),
        report.analysis.targets()
    );
    if matches!(provenance.source, DataSource::Cache) {
        let _ = writeln!(
            out,
            "          cached copy; pass --refresh to fetch from ChEMBL again"
        );
    }
}

fn render_filters(out: &mut String, filters: &Filters) {
    let activity_types = if filters.activity_types.is_empty() {
        "all".to_string()
    } else {
        filters
            .activity_types
            .iter()
            .map(|t| canonical_activity_type(t))
            .collect::<Vec<_>>()
            .join(", ")
    };
    let assay_types = if filters.assay_types.is_empty() {
        "all".to_string()
    } else {
        filters
            .assay_types
            .iter()
            .map(|t| format!("{} ({})", t.code(), t.label()))
            .collect::<Vec<_>>()
            .join(", ")
    };
    let organism = filters
        .organism
        .clone()
        .unwrap_or_else(|| "all".to_string());

    let _ = writeln!(
        out,
        "Filters   measurement types: {activity_types}  [--activity-type]"
    );
    let _ = writeln!(
        out,
        "          assay types: {assay_types}  [--assay-type]   organism: {organism}  [--organism]"
    );
    let _ = writeln!(
        out,
        "          censored ('>' '<' '>=' '<='): {}  [--censored flag|drop|only]",
        filters.censored.describe()
    );
    let _ = writeln!(
        out,
        "          ChEMBL data-validity warnings: {}  [--include-flagged]   potential duplicates: {}  [--exclude-duplicates]",
        if filters.include_validity_flagged {
            "included in summaries"
        } else {
            "counted, excluded from summaries"
        },
        if filters.exclude_potential_duplicates {
            "dropped"
        } else {
            "kept and counted"
        }
    );
    if filters.censored == CensoredPolicy::Only {
        let _ = writeln!(
            out,
            "          NOTE: only censored records are shown, so no summary can be computed."
        );
    }
}

fn render_warnings(out: &mut String, report: &Report) {
    if report.warnings.is_empty() {
        return;
    }
    out.push('\n');
    for warning in &report.warnings {
        let _ = writeln!(out, "!  {warning}");
    }
}

fn render_groups(out: &mut String, report: &Report, options: &RenderOptions) {
    let groups = &report.analysis.groups;
    out.push('\n');

    if groups.is_empty() {
        let _ = writeln!(
            out,
            "No activity records to summarise for {} under these filters.",
            report.compound.chembl_id
        );
        return;
    }

    let _ = writeln!(
        out,
        "Bioactivity — one row per target × assay type × measurement type × unit (never pooled)"
    );
    let _ = writeln!(
        out,
        "MEDIAN is a summary of n separate '=' measurements, not a measurement. IQR and RANGE show their spread."
    );
    out.push('\n');

    let shown = groups.len().min(options.limit.max(1));
    let rows = &groups[..shown];

    let target_width = rows
        .iter()
        .map(|g| g.key.target.display_name().chars().count().min(34))
        .max()
        .unwrap_or(10)
        .max(6);
    let organism_width = rows
        .iter()
        .map(|g| g.key.target.organism_label().chars().count().min(18))
        .max()
        .unwrap_or(8)
        .max(8);

    let _ = writeln!(
        out,
        "{:<tw$}  {:<14}  {:<ow$}  {:<5}  {:<6}  {:<6}  {:>4}  {:>10}  {:>21}  {:>21}  FLAGS",
        "TARGET",
        "TARGET ID",
        "ORGANISM",
        "ASSAY",
        "TYPE",
        "UNIT",
        "N",
        "MEDIAN",
        "IQR (Q1–Q3)",
        "RANGE (min–max)",
        tw = target_width,
        ow = organism_width,
    );

    for group in rows {
        let summary = group.summary.as_ref();
        let (n, median, iqr, range) = match summary {
            Some(s) if s.has_spread() => (
                s.n.to_string(),
                format_value(s.median),
                format!("{} – {}", format_value(s.q1), format_value(s.q3)),
                format!("{} – {}", format_value(s.min), format_value(s.max)),
            ),
            Some(s) => (
                s.n.to_string(),
                format_value(s.median),
                "n=1, no spread".to_string(),
                format_value(s.min),
            ),
            None => (
                "0".to_string(),
                "—".to_string(),
                "no '=' values".to_string(),
                "—".to_string(),
            ),
        };

        let _ = writeln!(
            out,
            "{:<tw$}  {:<14}  {:<ow$}  {:<5}  {:<6}  {:<6}  {:>4}  {:>10}  {:>21}  {:>21}  {}",
            truncate(group.key.target.display_name(), target_width),
            truncate(&group.key.target.chembl_id, 14),
            truncate(group.key.target.organism_label(), organism_width),
            group.key.assay_type.code(),
            truncate(&canonical_activity_type(&group.key.standard_type), 6),
            truncate(group.key.units.as_deref().unwrap_or("none"), 6),
            n,
            median,
            iqr,
            range,
            flags(group),
            tw = target_width,
            ow = organism_width,
        );
    }

    if groups.len() > shown {
        let _ = writeln!(
            out,
            "… {} more group(s) not shown (--limit {}).",
            groups.len() - shown,
            groups.len()
        );
    }

    out.push('\n');
    let _ = writeln!(
        out,
        "FLAGS  >n censored records · ?n no relation recorded · ∅n no value recorded · !n ChEMBL data-validity warning · ×n potential duplicate · mut: assay used a mutant"
    );
}

/// The compact FLAGS column, shared with the interactive explorer.
pub(crate) fn flags(group: &ActivityGroup) -> String {
    let mut parts: Vec<String> = Vec::new();
    if group.n_censored > 0 {
        parts.push(format!(">{}", group.n_censored));
    }
    if group.n_unknown_relation > 0 {
        parts.push(format!("?{}", group.n_unknown_relation));
    }
    if group.n_missing_value > 0 {
        parts.push(format!("∅{}", group.n_missing_value));
    }
    if group.n_validity_flagged > 0 {
        parts.push(format!("!{}", group.n_validity_flagged));
    }
    if group.n_potential_duplicate > 0 {
        parts.push(format!("×{}", group.n_potential_duplicate));
    }
    if !group.variants.is_empty() {
        parts.push(format!("mut:{}", group.variants.join("/")));
    }
    parts.join(" ")
}

fn render_notes(out: &mut String, report: &Report) {
    if report.analysis.notes.is_empty() {
        return;
    }
    let _ = writeln!(out, "What is not in these numbers");
    for note in &report.analysis.notes {
        let _ = writeln!(out, "  - {note}");
    }
}

fn render_records(out: &mut String, report: &Report, options: &RenderOptions) {
    out.push('\n');
    let _ = writeln!(out, "Individual records (the measurements themselves)");

    let shown_groups = report.analysis.groups.len().min(options.limit.max(1));
    for group in &report.analysis.groups[..shown_groups] {
        out.push('\n');
        let _ = writeln!(
            out,
            "  {} [{}] · assay {} · {} · {}",
            group.key.target.display_name(),
            group.key.target.chembl_id,
            group.key.assay_type,
            canonical_activity_type(&group.key.standard_type),
            group.key.units.as_deref().unwrap_or("no units")
        );
        if let Some(note) = group.missing_note() {
            let _ = writeln!(out, "  caveats: {note}");
        }
        let ids: Vec<i64> = group
            .activity_ids
            .iter()
            .copied()
            .take(options.records_per_group)
            .collect();
        let _ = writeln!(
            out,
            "  activity_id(s): {}{}",
            ids.iter()
                .map(|id| id.to_string())
                .collect::<Vec<_>>()
                .join(", "),
            if group.activity_ids.len() > ids.len() {
                format!(", … ({} total)", group.activity_ids.len())
            } else {
                String::new()
            }
        );
        if !group.censored_values.is_empty() {
            let listed: Vec<String> = group
                .censored_values
                .iter()
                .take(options.records_per_group)
                .map(|c| match c.value {
                    Some(value) => format!("{} {}", c.relation.symbol(), format_value(value)),
                    None => format!("{} (no value)", c.relation.symbol()),
                })
                .collect();
            let _ = writeln!(out, "  censored: {}", listed.join(", "));
        }
    }
}

fn render_footer(out: &mut String, report: &Report) {
    out.push('\n');
    let release = report
        .provenance
        .chembl_release
        .clone()
        .unwrap_or_else(|| "release not reported".to_string());
    let _ = writeln!(
        out,
        "Data: ChEMBL ({release}), {LICENSE_NAME} <{LICENSE_URL}>. Cite: {CITATION_DATABASE}"
    );
}

fn trim_phase(phase: f64) -> String {
    if (phase - phase.round()).abs() < f64::EPSILON {
        format!("{}", phase.round() as i64)
    } else {
        format!("{phase}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::{Analysis, analyse};
    use crate::app::{FetchInfo, Provenance};
    use chembl_api::{ActivityRecord, AssayType, CompoundProperties, Relation, TargetRef};

    fn record(id: i64, relation: &str, value: Option<f64>) -> ActivityRecord {
        ActivityRecord {
            activity_id: id,
            molecule_chembl_id: "CHEMBL941".to_string(),
            parent_molecule_chembl_id: None,
            assay_chembl_id: None,
            assay_type: AssayType::Binding,
            assay_variant_mutation: None,
            target: TargetRef {
                chembl_id: "CHEMBL1862".to_string(),
                pref_name: Some("Tyrosine-protein kinase ABL1".to_string()),
                organism: Some("Homo sapiens".to_string()),
            },
            standard_type: "IC50".to_string(),
            relation: Relation::parse(Some(relation)),
            value,
            units: Some("nM".to_string()),
            upper_value: None,
            text_value: None,
            pchembl_value: None,
            data_validity_comment: None,
            potential_duplicate: false,
            activity_comment: None,
            document_chembl_id: Some("CHEMBL1".to_string()),
            document_year: Some(2003),
        }
    }

    fn report_from(records: Vec<ActivityRecord>) -> Report {
        let analysis: Analysis = analyse(&records, &Filters::default());
        assert_eq!(analysis.counts.fetched, records.len());
        Report {
            query: "imatinib".to_string(),
            compound: Compound {
                chembl_id: "CHEMBL941".to_string(),
                pref_name: Some("IMATINIB".to_string()),
                molecule_type: Some("Small molecule".to_string()),
                max_phase: Some(4.0),
                parent_chembl_id: Some("CHEMBL941".to_string()),
                properties: CompoundProperties {
                    full_molformula: Some("C29H31N7O".to_string()),
                    full_mwt: Some(493.62),
                    ..CompoundProperties::default()
                },
            },
            other_matches: Vec::new(),
            activity_molecule_chembl_id: "CHEMBL941".to_string(),
            fetch: FetchInfo {
                total_count: Some(records.len() as i64),
                retrieved: records.len(),
                truncated: false,
                skipped: Vec::new(),
            },
            analysis,
            provenance: Provenance {
                source: DataSource::Network,
                api_base: "https://www.ebi.ac.uk/chembl/api/data".to_string(),
                chembl_release: Some("ChEMBL_37".to_string()),
                fetched_at: crate::util::now_unix(),
                cache_path: None,
            },
            warnings: Vec::new(),
        }
    }

    #[test]
    fn a_single_measurement_is_never_dressed_as_a_spread() {
        let text = render(
            &report_from(vec![record(1, "=", Some(40.0))]),
            &RenderOptions::default(),
        );
        assert!(text.contains("n=1, no spread"), "{text}");
        assert!(text.contains("not a measurement"), "{text}");
    }

    #[test]
    fn the_active_measurement_type_and_units_are_always_visible() {
        let text = render(
            &report_from(vec![record(1, "=", Some(40.0)), record(2, "=", Some(60.0))]),
            &RenderOptions::default(),
        );
        assert!(text.contains("IC50"), "{text}");
        assert!(text.contains("nM"), "{text}");
        assert!(text.contains("TYPE"), "{text}");
        assert!(text.contains("MEDIAN"), "{text}");
        assert!(text.contains("IQR"), "{text}");
    }

    #[test]
    fn filters_are_printed_with_the_flag_that_changes_them() {
        let text = render(
            &report_from(vec![record(1, "=", Some(40.0))]),
            &RenderOptions::default(),
        );
        for expected in [
            "--activity-type",
            "--assay-type",
            "--organism",
            "--censored",
            "--include-flagged",
            "--exclude-duplicates",
        ] {
            assert!(
                text.contains(expected),
                "`{expected}` missing from:\n{text}"
            );
        }
    }

    #[test]
    fn censored_and_missing_records_are_flagged_in_the_table() {
        let text = render(
            &report_from(vec![
                record(1, "=", Some(40.0)),
                record(2, ">", Some(10_000.0)),
                record(3, "", None),
            ]),
            &RenderOptions::default(),
        );
        assert!(text.contains(">1"), "censored count missing:\n{text}");
        assert!(text.contains("∅1"), "missing-value count missing:\n{text}");
        assert!(text.contains("no numeric value"), "{text}");
    }

    #[test]
    fn provenance_and_licence_are_always_shown() {
        let text = render(
            &report_from(vec![record(1, "=", Some(40.0))]),
            &RenderOptions::default(),
        );
        assert!(text.contains("ChEMBL_37"), "{text}");
        assert!(text.contains("CC BY-SA 3.0"), "{text}");
        assert!(text.contains("Cite:"), "{text}");
    }

    #[test]
    fn an_empty_result_says_so_plainly() {
        let text = render(&report_from(Vec::new()), &RenderOptions::default());
        assert!(text.contains("No activity records to summarise"), "{text}");
    }
}
