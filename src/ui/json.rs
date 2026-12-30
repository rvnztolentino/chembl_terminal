//! `--json` output: the same report, machine readable.

use serde::Serialize;

use crate::app::Report;
use crate::{
    ATTRIBUTION_NOTE, CITATION_DATABASE, CITATION_WEB_SERVICES, LICENSE_NAME, LICENSE_URL,
};

/// Bumped when the JSON changes in a breaking way. Version 3 spells
/// `key.standard_type` as ChEMBL does (`Ki`, not `KI`).
pub const SCHEMA_VERSION: u32 = 3;

#[derive(Debug, Serialize)]
struct Attribution {
    license: &'static str,
    license_url: &'static str,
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
}

/// Render a report as pretty-printed JSON.
pub fn render(report: &Report) -> Result<String, serde_json::Error> {
    let envelope = Envelope {
        schema_version: SCHEMA_VERSION,
        tool: env!("CARGO_PKG_NAME"),
        tool_version: env!("CARGO_PKG_VERSION"),
        attribution: Attribution {
            license: LICENSE_NAME,
            license_url: LICENSE_URL,
            citation_database: CITATION_DATABASE,
            citation_web_services: CITATION_WEB_SERVICES,
            note: ATTRIBUTION_NOTE,
        },
        summary_semantics: "Each group is one target, mutant form, assay type, standard_type and unit. \
             `variant` is the mutant as ChEMBL names it, or null when none is recorded. `summary` is computed \
             only from records whose relation is '='; n is its sample size. Censored records \
             ('>', '<', '>=', '<=') are listed in `censored_values` and never summarised. \
             Records with no value are counted in `n_missing_value` and never interpolated.",
        report,
    };
    serde_json::to_string_pretty(&envelope)
}
