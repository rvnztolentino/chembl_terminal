//! `--json` output: the same report, machine readable.

use std::collections::HashSet;

use chembl_api::ActivityRecord;
use serde::Serialize;

use crate::analysis::exclusion_reason;
use crate::app::Report;
use crate::{
    ATTRIBUTION_NOTE, CITATION_DATABASE, CITATION_PRIMARY, CITATION_WEB_SERVICES, LICENSE_NAME,
    LICENSE_URL,
};

/// Bumped when the JSON changes in a breaking way. Version 6 adds the section
/// `molecules` for DNA, lipids, metals and other molecular targets that are
/// not a single protein, which were under `unverified`; moves groups of complexes from
/// `proteins` to `families`; and puts a `target_type` this tool does not
/// recognise under `unknown-type`. `target_kind` names each of them. A field
/// added beside the others does not change the version.
pub const SCHEMA_VERSION: u32 = 6;

#[derive(Debug, Serialize)]
struct Attribution {
    license: &'static str,
    license_url: &'static str,
    citation_primary: &'static str,
    citation_database: &'static str,
    citation_web_services: &'static str,
    note: &'static str,
}

#[derive(Debug, Serialize)]
struct Envelope<'a> {
    schema_version: u32,
    tool: &'static str,
    tool_version: &'static str,
    attribution: Attribution,
    /// How to read the summaries, stated in the payload itself so a consumer
    /// cannot mistake a median for a measurement.
    summary_semantics: &'static str,
    #[serde(flatten)]
    report: &'a Report,
    /// The records behind the groups, matched to them by `activity_ids`.
    #[serde(skip_serializing_if = "Option::is_none")]
    records: Option<Vec<Record<'a>>>,
}

/// One measurement as ChEMBL reports it, and its place in the summaries.
#[derive(Debug, Serialize)]
struct Record<'a> {
    #[serde(flatten)]
    record: &'a ActivityRecord,
    /// Null when the record is counted in its group's summary.
    left_out_because: Option<&'static str>,
}

/// Render a report as pretty-printed JSON, with every record behind the
/// groups when `show_records` is set.
pub fn render(report: &Report, show_records: bool) -> Result<String, serde_json::Error> {
    let records = show_records.then(|| {
        let grouped: HashSet<i64> = report
            .analysis
            .groups
            .iter()
            .flat_map(|group| group.activity_ids.iter().copied())
            .collect();
        report
            .records
            .iter()
            .filter(|record| grouped.contains(&record.activity_id))
            .map(|record| Record {
                record,
                left_out_because: exclusion_reason(record, &report.analysis.filters),
            })
            .collect()
    });
    let envelope = Envelope {
        schema_version: SCHEMA_VERSION,
        tool: env!("CARGO_PKG_NAME"),
        tool_version: env!("CARGO_PKG_VERSION"),
        attribution: Attribution {
            license: LICENSE_NAME,
            license_url: LICENSE_URL,
            citation_primary: CITATION_PRIMARY,
            citation_database: CITATION_DATABASE,
            citation_web_services: CITATION_WEB_SERVICES,
            note: ATTRIBUTION_NOTE,
        },
        summary_semantics: "Each group is one target, mutant form, assay type, standard_type and unit. \
             `variant` is the mutant as ChEMBL names it, or null when none is recorded. `summary` is computed \
             only from records whose relation is '='; n is its sample size. `scale` is what the median and \
             quartiles were calculated on: a log scale for concentrations, a linear one for everything else. \
             Potential duplicates and records with a data-validity warning are left out unless the filters \
             include them; when nothing is left, `no_summary_because` says why. `n_other_form` counts records \
             measured on another form of the compound, such as a salt. Censored records \
             ('>', '<', '>=', '<=') are listed in `censored_values` and never summarised. \
             Every record of a group is counted in exactly one of `n_exact` (an '=' value, whether or not \
             the summary uses it), `n_censored` (a bound, even one without a number), `n_unknown_relation` \
             (a value whose relation is missing, approximate or not recognised) and \
             `n_without_value_or_bound` (neither), so those four add up to `n_records`. `n_inactive` and \
             `n_missing_value` overlap the four and are not part of that total: `n_inactive` counts records \
             ChEMBL reports as inactive, which are results rather than missing values, and \
             `n_missing_value` counts records with no value that are not reported inactive. Nothing missing \
             is interpolated. A group whose unit is a reciprocal concentration, such as M-1, usually holds an \
             association constant, where a larger value means tighter binding; it is never converted. \
             `target_kind` is ChEMBL's target_type as this tool reads it, and `section` groups the rows by \
             it: only `proteins` (one named protein or defined complex) supports a statement about potency \
             at a named protein, `chimeric` is potency at a fusion construct rather than at either protein \
             alone, `families` is a protein family or a group of complexes and does not say which member \
             was measured, `molecules` is potency at a molecular target that is not a single protein, \
             such as a nucleic acid, lipid, metal, sugar or small molecule, where some entries name only \
             the kind of molecule and not which one, `phenotypic` is a cell or organism \
             readout, `unverified` covers only the unchecked, ADMET and non-molecular rows and those whose \
             target ChEMBL itself calls unknown, and `unknown-type` means the type was not looked up, or is \
             one this tool does not recognise, given as `target_kind.other`. \
             `n_without_units` counts records with no unit; only records that also carry no value are folded \
             into a row that has one, so a value recorded without units keeps a row of its own, with \
             `units` null. \
             `median_pchembl` and `n_pchembl` report ChEMBL's own pchembl_value and are never computed \
             here. `confidence` is present only with --assay-confidence and holds ChEMBL's assay confidence \
             scores (0 to 9) for the assays behind the row; it is null for a row that was not looked \
             up, which is not a statement about its assays. With --assay-confidence=MIN, rows whose \
             lowest score is below MIN are not in `groups` at all, and the notes say how many went. \
             `confidence_filter` is present only then. Each section is tested in table order until --limit \
             rows pass, so the groups after that stay in `groups` with `confidence` null: they have not been \
             tested against the minimum and may fall below it. A section that reaches `rows_scanned_cap` \
             first keeps only the rows that passed. Per section, `n_rows` is the rows before the filter, \
             `n_tested` those held against the minimum, `n_passed` those kept by it, \
             `n_passed_without_score` how many of those were kept because no score is known, and `n_kept` \
             the rows left in `groups`, tested or not.",
        report,
        records,
    };
    serde_json::to_string_pretty(&envelope)
}
