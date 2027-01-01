//! Plain-text rendering of a [`Report`].

use std::fmt;

use crate::analysis::{
    ActivityGroup, CensoredPolicy, Filters, GroupRecord, Section, group_records,
    is_reported_inactive,
};
use crate::app::{DataSource, Report};
use crate::ui::{RenderOptions, assay_code, assay_name, exact_value, shown_rows, target_label};
use crate::util::{
    canonical_activity_type, format_age, format_property, format_utc, format_value, printable,
    truncate, truncate_middle,
};
use crate::{CITATION_DATABASE, LICENSE_NAME, LICENSE_URL};
use chembl_api::Compound;

/// The text being built. Everything written goes through [`printable`], so no
/// name or unit can smuggle control characters into the terminal: only the
/// line break that ends a `writeln!` is kept.
struct Page(String);

impl Page {
    /// What `write!` and `writeln!` call.
    fn write_fmt(&mut self, text: fmt::Arguments<'_>) -> fmt::Result {
        let text = text.to_string();
        let (line, end) = match text.strip_suffix('\n') {
            Some(line) => (line, "\n"),
            None => (text.as_str(), ""),
        };
        self.0.push_str(&printable(line));
        self.0.push_str(end);
        Ok(())
    }

    fn blank_line(&mut self) {
        self.0.push('\n');
    }
}

/// Render the whole report as text.
pub fn render(report: &Report, options: &RenderOptions) -> String {
    let mut out = Page(String::with_capacity(4_096));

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

    out.0
}

fn render_header(out: &mut Page, compound: &Compound) {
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
    out.blank_line();
}

fn render_provenance(out: &mut Page, report: &Report) {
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

fn render_filters(out: &mut Page, filters: &Filters) {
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
        "          ChEMBL data-validity warnings: {}  [--include-flagged]   potential duplicates: {}  [--include-duplicates]",
        if filters.include_validity_flagged {
            "included in summaries"
        } else {
            "counted, excluded from summaries"
        },
        if filters.include_potential_duplicates {
            "included in summaries"
        } else {
            "counted, excluded from summaries"
        }
    );
    if filters.censored == CensoredPolicy::Only {
        let _ = writeln!(
            out,
            "          NOTE: only censored records are shown, so no summary can be computed."
        );
    }
}

fn render_warnings(out: &mut Page, report: &Report) {
    if report.warnings.is_empty() {
        return;
    }
    out.blank_line();
    for warning in &report.warnings {
        let _ = writeln!(out, "!  {warning}");
    }
}

fn render_groups(out: &mut Page, report: &Report, options: &RenderOptions) {
    let groups = &report.analysis.groups;
    out.blank_line();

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
        "Bioactivity — one row per target × mutant × assay type × measurement type × unit (never pooled)"
    );
    let _ = writeln!(
        out,
        "MEDIAN is a summary of n separate '=' measurements, not a measurement. IQR and RANGE show their spread."
    );
    let _ = writeln!(
        out,
        "MEDIAN and IQR use a log scale for concentrations, and a linear one for everything else."
    );
    let _ = writeln!(
        out,
        "Rows are grouped by what ChEMBL calls the target, most interpretable first; --limit applies to each section."
    );
    let _ = writeln!(
        out,
        "pCHEMBL, where ChEMBL gives one, is ChEMBL's own value (-log10 molar, so 9 is 1 nM), never computed here."
    );

    // One set of widths for the whole table, so the sections line up.
    let per_section = options.limit.max(1);
    let shown: Vec<&ActivityGroup> = shown_rows(groups, per_section)
        .into_iter()
        .filter_map(|row| groups.get(row))
        .collect();
    let cells: Vec<[String; COLUMNS]> = shown.iter().map(|group| row_cells(group)).collect();
    // These columns cost width, so each appears only when there is something
    // to put in it.
    let optional = Optional {
        pchembl: shown.iter().any(|group| group.median_pchembl.is_some()),
        confidence: shown.iter().any(|group| group.confidence.is_some()),
    };
    let widths = column_widths(&cells, options.width, optional);

    for section in Section::ALL {
        let in_section: Vec<(&&ActivityGroup, &[String; COLUMNS])> = shown
            .iter()
            .zip(&cells)
            .filter(|(group, _)| group.section == section)
            .collect();
        if in_section.is_empty() {
            continue;
        }
        out.blank_line();
        let _ = writeln!(out, "{}: {}", section.heading(), section.describe());
        push_row(out, &HEADINGS.map(str::to_string), &widths, optional);
        for (group, cells) in in_section {
            let mut row = cells.clone();
            row[TARGET] = target_label(&group.key, widths[TARGET]);
            row[ORGANISM] = truncate(&row[ORGANISM], widths[ORGANISM]);
            // Only past the cap. The end is kept, since that is where types
            // like "... Increase - Activity Score" differ.
            for column in [TYPE, UNIT] {
                row[column] = truncate_middle(&row[column], widths[column]);
            }
            push_row(out, &row, &widths, optional);
        }
        let total = groups.iter().filter(|g| g.section == section).count();
        if total > per_section {
            let _ = writeln!(
                out,
                "… {} more row(s) in this section (--limit {per_section}).",
                total - per_section
            );
        }
    }

    out.blank_line();
    let _ = writeln!(
        out,
        "FLAGS  >n censored records · ?n relation missing or approximate (~) · ∅n no value recorded · ¬n reported inactive at the concentration tested · !n ChEMBL data-validity warning · ×n potential duplicate · &n measured on another form, such as a salt"
    );
    let _ = writeln!(
        out,
        "       ½ fewer than half the records gave a measurable number, the rest being bounds or inactives, so the median is biased towards potency · ↔ values too widely spread for a median"
    );
    if shown.iter().any(|group| group.key.is_reciprocal()) {
        let _ = writeln!(
            out,
            "       ↑ reciprocal unit such as M-1, usually an association constant: a larger value means tighter binding, the opposite of the other rows"
        );
    }
    if shown
        .iter()
        .any(|group| group.key.assay_type.code().is_empty())
    {
        let _ = writeln!(out, "ASSAY  — ChEMBL records no assay type");
    }
    if optional.confidence {
        let _ = writeln!(
            out,
            "CONF   ChEMBL's own confidence that the assays behind the row measure the named target, lowest-median of 9; ? when no score is known"
        );
    }
}

const COLUMNS: usize = 13;
const TARGET: usize = 0;
const ORGANISM: usize = 2;
const TYPE: usize = 4;
const UNIT: usize = 5;
/// Left out of the table when no row has a value.
const PCHEMBL: usize = 8;
/// Left out unless --assay-confidence asked for it.
const CONFIDENCE: usize = 11;
const FLAGS: usize = 12;
/// The columns from here up to FLAGS hold numbers, aligned to the right.
const FIRST_NUMBER: usize = 6;
const HEADINGS: [&str; COLUMNS] = [
    "TARGET",
    "TARGET ID",
    "ORGANISM",
    "ASSAY",
    "TYPE",
    "UNIT",
    "N",
    "MEDIAN",
    "pCHEMBL",
    "IQR (Q1–Q3)",
    "RANGE (min–max)",
    "CONF",
    "FLAGS",
];
/// Widths used when there is room. The names, types and units take what they
/// need, up to this.
const FULL_WIDTHS: [usize; COLUMNS] = [34, 14, 18, 5, 24, 28, 4, 10, 7, 21, 21, 5, 0];
/// Names are not shortened below this; a narrower terminal wraps the lines.
const SHORTEST_TARGET: usize = 16;
const SHORTEST_ORGANISM: usize = 8;

fn row_cells(group: &ActivityGroup) -> [String; COLUMNS] {
    let (n, median, iqr, range) = match &group.summary {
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
            group
                .no_summary_because
                .map_or("no summary", |why| why.short())
                .to_string(),
            "—".to_string(),
        ),
    };
    let key = &group.key;
    [
        target_label(key, usize::MAX),
        truncate(&key.target.chembl_id, 14),
        key.target.organism_label().to_string(),
        assay_code(&key.assay_type).to_string(),
        canonical_activity_type(&key.standard_type),
        key.units.as_deref().unwrap_or("none").to_string(),
        n,
        median,
        group
            .median_pchembl
            .map(|value| format!("{value:.2}"))
            .unwrap_or_else(|| "—".to_string()),
        iqr,
        range,
        match &group.confidence {
            Some(confidence) => match (confidence.lowest, confidence.median) {
                (Some(lowest), Some(median)) if lowest != median => format!("{lowest}-{median}"),
                (Some(lowest), _) => lowest.to_string(),
                _ => "?".to_string(),
            },
            None => "—".to_string(),
        },
        flags(group),
    ]
}

/// The usual widths, or narrower ones when the table would not fit `limit`.
/// Padding goes first, then the organism and the target are shortened.
/// Numbers, IDs, types and units never are: a unit cut short can read as a
/// different one.
/// Which of the columns that are not always useful are on show.
#[derive(Debug, Clone, Copy)]
struct Optional {
    pchembl: bool,
    confidence: bool,
}

impl Optional {
    /// Whether this column is printed at all.
    fn shows(self, column: usize) -> bool {
        match column {
            PCHEMBL => self.pchembl,
            CONFIDENCE => self.confidence,
            _ => true,
        }
    }

    /// How many columns the table holds.
    fn count(self) -> usize {
        COLUMNS - usize::from(!self.pchembl) - usize::from(!self.confidence)
    }
}

fn column_widths(
    cells: &[[String; COLUMNS]],
    limit: Option<usize>,
    optional: Optional,
) -> [usize; COLUMNS] {
    let content: [usize; COLUMNS] = std::array::from_fn(|column| {
        cells
            .iter()
            .map(|row| row[column].chars().count())
            .chain([HEADINGS[column].chars().count()])
            .max()
            .unwrap_or(0)
    });
    let mut widths = FULL_WIDTHS;
    for column in [TARGET, ORGANISM, TYPE, UNIT] {
        widths[column] = content[column].min(FULL_WIDTHS[column]);
    }

    for column in [PCHEMBL, CONFIDENCE] {
        if !optional.shows(column) {
            widths[column] = 0;
        }
    }
    let columns = optional.count();
    let line = |widths: &[usize; COLUMNS]| {
        widths[..FLAGS].iter().sum::<usize>() + content[FLAGS] + 2 * (columns - 1)
    };
    let Some(limit) = limit.filter(|&limit| line(&widths) > limit) else {
        return widths;
    };
    for column in 0..FLAGS {
        if !optional.shows(column) {
            continue;
        }
        widths[column] = widths[column].min(content[column]);
    }
    for (column, shortest) in [(ORGANISM, SHORTEST_ORGANISM), (TARGET, SHORTEST_TARGET)] {
        let excess = line(&widths).saturating_sub(limit);
        let spare = widths[column].saturating_sub(shortest);
        widths[column] -= excess.min(spare);
    }
    widths
}

fn push_row(
    out: &mut Page,
    cells: &[String; COLUMNS],
    widths: &[usize; COLUMNS],
    optional: Optional,
) {
    for (column, (cell, &width)) in cells.iter().zip(widths).enumerate() {
        if !optional.shows(column) {
            continue;
        }
        let _ = match column {
            FLAGS => writeln!(out, "{cell}"),
            FIRST_NUMBER.. => write!(out, "{cell:>width$}  "),
            _ => write!(out, "{cell:<width$}  "),
        };
    }
}

/// The compact FLAGS column, shared with the interactive explorer.
pub(crate) fn flags(group: &ActivityGroup) -> String {
    let mut parts: Vec<String> = Vec::new();
    // First, since a narrow window cuts the end: it reverses how the row reads.
    if group.key.is_reciprocal() {
        parts.push("↑".to_string());
    }
    if group.n_censored > 0 {
        parts.push(format!(">{}", group.n_censored));
    }
    if group.n_unknown_relation > 0 {
        parts.push(format!("?{}", group.n_unknown_relation));
    }
    if group.n_missing_value > 0 {
        parts.push(format!("∅{}", group.n_missing_value));
    }
    if group.n_inactive > 0 {
        parts.push(format!("¬{}", group.n_inactive));
    }
    if group.n_validity_flagged > 0 {
        parts.push(format!("!{}", group.n_validity_flagged));
    }
    if group.n_potential_duplicate > 0 {
        parts.push(format!("×{}", group.n_potential_duplicate));
    }
    if group.n_other_form > 0 {
        parts.push(format!("&{}", group.n_other_form));
    }
    if group.median_is_from_a_minority() {
        parts.push("½".to_string());
    }
    if group.is_too_wide() {
        parts.push("↔".to_string());
    }
    parts.join(" ")
}

fn render_notes(out: &mut Page, report: &Report) {
    if report.analysis.notes.is_empty() {
        return;
    }
    let _ = writeln!(out, "What is not in these numbers");
    for note in &report.analysis.notes {
        let _ = writeln!(out, "  - {note}");
    }
}

fn render_records(out: &mut Page, report: &Report, options: &RenderOptions) {
    out.blank_line();
    let _ = writeln!(out, "Individual records (the measurements themselves)");

    let shown = shown_rows(&report.analysis.groups, options.limit);
    for group in shown
        .into_iter()
        .filter_map(|row| report.analysis.groups.get(row))
    {
        out.blank_line();
        let _ = writeln!(
            out,
            "  {} [{}] · {} · assay {} · {} · {}",
            target_label(&group.key, usize::MAX),
            group.key.target.chembl_id,
            group.target_kind.label(),
            assay_name(&group.key.assay_type),
            canonical_activity_type(&group.key.standard_type),
            group.key.units.as_deref().unwrap_or("no units")
        );
        if let Some(note) = group.missing_note() {
            let _ = writeln!(out, "  caveats: {note}");
        }
        let records = group_records(group, &report.records, &report.analysis.filters);
        for row in records.iter().take(options.records_per_group) {
            let _ = writeln!(out, "    {}", record_line(row));
        }
        let hidden = records.len().saturating_sub(options.records_per_group);
        if hidden > 0 {
            let _ = writeln!(
                out,
                "    … {hidden} more record(s) not shown (--json --show-records lists all)"
            );
        }
    }
}

/// One measurement as ChEMBL reports it, and why it was left out, if it was.
fn record_line(row: &GroupRecord<'_>) -> String {
    let record = row.record;
    let mut value = exact_value(record);
    if record.value.is_some() {
        value = format!("{value} {}", record.units.as_deref().unwrap_or("(no unit)"));
    }
    let mut parts = vec![
        value,
        record
            .document_year
            .map_or("year not recorded".to_string(), |year| year.to_string()),
        format!("activity {}", record.activity_id),
        format!(
            "assay {}",
            record.assay_chembl_id.as_deref().unwrap_or("not recorded")
        ),
        match record.molecule_chembl_id.as_str() {
            "" => "tested form not recorded".to_string(),
            form => format!("tested as {form}"),
        },
    ];
    if is_reported_inactive(record) {
        parts.push("ChEMBL reports it inactive".to_string());
    }
    if let Some(pchembl) = record.pchembl_value {
        // ChEMBL's own value; never computed here.
        parts.push(format!("pChEMBL {pchembl} (from ChEMBL)"));
    }
    if let Some(reason) = row.excluded {
        parts.push(format!("left out: {reason}"));
    }
    parts.join(" · ")
}

fn render_footer(out: &mut Page, report: &Report) {
    out.blank_line();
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
    fn kinds() -> crate::analysis::TargetKinds {
        crate::analysis::TargetKinds::default()
    }

    use super::*;
    use crate::analysis::{Analysis, analyse};
    use crate::app::{FetchInfo, Provenance};
    use chembl_api::{ActivityRecord, AssayType, Relation, TargetRef};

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

    fn record(id: i64, relation: &str, value: Option<f64>) -> ActivityRecord {
        let target = target("CHEMBL1862", "Tyrosine-protein kinase ABL1");
        let mut record = ActivityRecord::new(id, "CHEMBL941", target, "IC50");
        record.assay_type = AssayType::Binding;
        record.relation = Relation::parse(Some(relation));
        record.value = value;
        record.units = Some("nM".to_string());
        record.document_chembl_id = Some("CHEMBL1".to_string());
        record.document_year = Some(2003);
        record
    }

    fn report_from(records: Vec<ActivityRecord>) -> Report {
        let analysis: Analysis = analyse(&records, "CHEMBL941", &kinds(), &Filters::default());
        assert_eq!(analysis.counts.fetched, records.len());
        let mut compound = Compound::new("CHEMBL941");
        compound.pref_name = Some("IMATINIB".to_string());
        compound.molecule_type = Some("Small molecule".to_string());
        compound.max_phase = Some(4.0);
        compound.parent_chembl_id = Some("CHEMBL941".to_string());
        compound.properties.full_molformula = Some("C29H31N7O".to_string());
        compound.properties.full_mwt = Some(493.62);
        Report {
            target_kinds: kinds(),
            query: "imatinib".to_string(),
            compound,
            other_matches: Vec::new(),
            activity_molecule_chembl_id: "CHEMBL941".to_string(),
            fetch: FetchInfo {
                total_count: Some(records.len() as i64),
                retrieved: records.len(),
                truncated: false,
                skipped: Vec::new(),
            },
            analysis,
            records,
            provenance: Provenance {
                source: DataSource::Network,
                api_base: "https://www.ebi.ac.uk/chembl/api/data".to_string(),
                chembl_release: Some("ChEMBL_37".to_string()),
                fetched_at: crate::util::now_unix(),
                cache_path: None,
            },
            confidence_filter: None,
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
            "--include-duplicates",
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
    fn show_records_prints_each_measurement_exactly() {
        let full = with(record(101, "=", Some(43.651_58)), |r| {
            r.molecule_chembl_id = "CHEMBL1642".to_string();
            r.assay_chembl_id = Some("CHEMBL846551".to_string());
            r.pchembl_value = Some(7.36);
        });
        let duplicate = with(record(102, "=", Some(50.0)), |r| {
            r.potential_duplicate = true
        });
        let sparse = with(record(103, "", None), |r| {
            r.molecule_chembl_id = String::new();
            r.units = Some("nM".to_string());
            r.document_year = None;
        });
        let records = vec![full, duplicate, sparse, record(104, ">", Some(10_000.0))];
        let options = RenderOptions {
            show_records: true,
            ..RenderOptions::default()
        };
        let text = render(&report_from(records), &options);
        for expected in [
            "= 43.65158 nM · 2003 · activity 101 · assay CHEMBL846551 · tested as CHEMBL1642 · pChEMBL 7.36 (from ChEMBL)\n",
            "= 50 nM · 2003 · activity 102 · assay not recorded · tested as CHEMBL941 · left out: potential duplicate\n",
            "no value · year not recorded · activity 103 · assay not recorded · tested form not recorded · left out: no value recorded\n",
            "> 10000 nM · 2003 · activity 104 · assay not recorded · tested as CHEMBL941 · left out: a bound, not an exact value\n",
        ] {
            assert!(text.contains(expected), "`{expected}` missing:\n{text}");
        }
    }

    #[test]
    fn show_records_says_how_many_are_hidden() {
        let records = (1..=13)
            .map(|id| record(id, "=", Some(id as f64)))
            .collect();
        let options = RenderOptions {
            show_records: true,
            ..RenderOptions::default()
        };
        let text = render(&report_from(records), &options);
        assert_eq!(text.matches(" · activity ").count(), 10, "{text}");
        assert!(text.contains("3 more record(s) not shown"), "{text}");
    }

    #[test]
    fn a_row_of_only_duplicates_shows_no_median_and_says_why() {
        let duplicate = with(record(1, "=", Some(50.0)), |r| r.potential_duplicate = true);
        let text = render(&report_from(vec![duplicate]), &RenderOptions::default());
        let row = text
            .lines()
            .find(|line| line.starts_with("Tyrosine"))
            .expect("the row");
        assert!(
            row.contains("only duplicates") && !row.contains("50.0"),
            "{row}"
        );
        assert!(row.contains("×1"), "{row}");
    }

    #[test]
    fn records_of_another_form_are_counted_in_the_row() {
        let salt = with(record(2, "=", Some(60.0)), |r| {
            r.molecule_chembl_id = "CHEMBL1642".to_string()
        });
        let text = render(
            &report_from(vec![record(1, "=", Some(40.0)), salt]),
            &RenderOptions::default(),
        );
        let row = text
            .lines()
            .find(|line| line.starts_with("Tyrosine"))
            .expect("the row");
        assert!(row.contains("&1"), "{row}");
        assert!(text.contains("&n measured on another form"), "{text}");
        assert!(text.contains("log scale"), "{text}");
    }

    /// Rows with long names, wide numbers and flags.
    fn wide_report() -> Report {
        let mut records = vec![
            record(1, "=", Some(0.000_123)),
            record(2, "=", Some(123_456_789.0)),
            record(3, ">", Some(10_000.0)),
        ];
        for (id, mutation) in [(4, "T315I"), (5, "E255K")] {
            records.push(with(record(id, "=", Some(40.0)), |r| {
                r.assay_variant_mutation = Some(mutation.to_string())
            }));
        }
        for record in &mut records {
            record.target.organism = Some("Rattus norvegicus".to_string());
        }
        report_from(records)
    }

    #[test]
    fn the_table_is_split_into_sections_a_reader_can_tell_apart() {
        let mut records = vec![record(1, "=", Some(10.0)), record(2, "=", Some(20.0))];
        for id in 3..=6 {
            let mut cell = record(id, "=", Some(100.0 * id as f64));
            cell.target = target("CHEMBL385", "K562");
            records.push(cell);
        }
        let analysis = analyse(
            &records,
            "CHEMBL941",
            &{
                let mut kinds = crate::analysis::TargetKinds::default();
                kinds.insert("CHEMBL1862", Some("SINGLE PROTEIN"));
                kinds.insert("CHEMBL385", Some("CELL-LINE"));
                kinds
            },
            &Filters::default(),
        );
        let mut report = report_from(records);
        report.analysis = analysis;
        let text = render(&report, &RenderOptions::default());

        let proteins = text
            .find("Single proteins and complexes: potency at the named protein")
            .expect("a protein heading");
        let cells = text
            .find("Cells, organisms and tissue: a cell or organism readout")
            .expect("a cell heading");
        assert!(proteins < cells, "proteins come first:\n{text}");
        // The cell line has more records, and is still below the protein.
        assert!(
            text.find("K562").expect("the cell row") > text.find("ABL1").expect("the protein row"),
            "{text}"
        );
        assert!(text.contains("--limit applies to each section"), "{text}");
        // What a section means is said once, above its rows; the notes only
        // count it.
        for section in [Section::Proteins, Section::Phenotypic] {
            assert_eq!(text.matches(section.describe()).count(), 1, "{text}");
            assert_eq!(text.matches(section.heading()).count(), 2, "{text}");
        }
    }

    /// The cells of the row whose target name starts with `name`.
    fn row<'a>(text: &'a str, name: &str) -> Vec<&'a str> {
        text.lines()
            .find(|line| line.starts_with(name))
            .expect("the row")
            .split_whitespace()
            .collect()
    }

    #[test]
    fn types_and_units_are_shown_in_full() {
        let measured = |kind: &str, unit: &str| {
            let one = with(record(1, "=", Some(40.0)), |r| {
                r.standard_type = kind.to_string();
                r.units = Some(unit.to_string());
                r.target = target("CHEMBL1", "KB");
            });
            let mut report = report_from(vec![one.clone()]);
            let all = Filters {
                activity_types: Vec::new(),
                ..Filters::default()
            };
            report.analysis = analyse(&[one], "CHEMBL941", &kinds(), &all);
            report
        };
        // In characters, since `…` is several bytes.
        let column = |line: &str, cell: &str| {
            let at = line.find(cell).expect("the cell");
            line[..at].chars().count()
        };
        for (kind, unit) in [
            ("IC50", "ug.mL-1"),
            ("IC50", "ug.mL-2"),
            ("IC50", "10'-11uM"),
            ("Inhibition", "%"),
            ("Activity", "nM"),
            ("Potency", "nM"),
            ("Ratio", "pM.(10e6*cells)-1.min-1"),
        ] {
            // A narrow terminal shortens the names, never these.
            for width in [None, Some(60)] {
                let text = render(
                    &measured(kind, unit),
                    &RenderOptions {
                        width,
                        ..RenderOptions::default()
                    },
                );
                let cells = row(&text, "KB");
                assert!(
                    cells.contains(&kind) && cells.contains(&unit),
                    "{width:?} {cells:?}"
                );
                // The heading still sits over its column.
                let heading = text
                    .lines()
                    .find(|line| line.starts_with("TARGET "))
                    .expect("a heading");
                let line = text
                    .lines()
                    .find(|line| line.starts_with("KB"))
                    .expect("the row");
                assert_eq!(column(heading, "UNIT"), column(line, unit), "{text}");
            }
        }
        // A longer string than any unit should be does not push the numbers
        // off the screen, and keeps the end that may tell it from another.
        let long = format!("{}-1", "x".repeat(500));
        let text = render(&measured("IC50", &long), &RenderOptions::default());
        let cells = row(&text, "KB");
        let unit = cells.iter().find(|cell| cell.contains('…')).expect("cut");
        assert!(
            unit.chars().count() == 28 && unit.ends_with("x-1"),
            "{unit}"
        );
    }

    #[test]
    fn a_missing_assay_type_is_a_dash_with_a_legend() {
        let missing = with(record(1, "=", Some(40.0)), |r| {
            r.target = target("CHEMBL1", "KB");
            r.assay_type = AssayType::Other(String::new());
        });
        let unassigned = with(record(2, "=", Some(40.0)), |r| {
            r.target = target("CHEMBL2", "HT-29");
            r.assay_type = AssayType::Unassigned;
        });
        let options = RenderOptions {
            show_records: true,
            ..RenderOptions::default()
        };
        let text = render(&report_from(vec![missing, unassigned.clone()]), &options);
        // Name, ID, a two-word organism, then the assay type.
        assert_eq!(row(&text, "KB")[4], "—", "{text}");
        assert_eq!(row(&text, "HT-29")[4], "U", "ChEMBL's own code stays");
        assert!(
            text.contains("ASSAY  — ChEMBL records no assay type"),
            "{text}"
        );
        assert!(text.contains("assay type not recorded ·"), "{text}");

        let text = render(&report_from(vec![unassigned]), &options);
        assert!(!text.contains("records no assay type"), "{text}");
    }

    #[test]
    fn a_reciprocal_unit_is_flagged_with_a_legend() {
        let constant = with(record(1, "=", Some(2.0e6)), |r| {
            r.standard_type = "Ki".to_string();
            r.units = Some("M-1".to_string());
        });
        let text = render(&report_from(vec![constant]), &RenderOptions::default());
        let cells = row(&text, "Tyrosine");
        assert!(
            cells.contains(&"↑") && cells.contains(&"2.000e6"),
            "{cells:?}"
        );
        assert!(text.contains("↑ reciprocal unit such as M-1"), "{text}");

        let plain = report_from(vec![record(1, "=", Some(40.0))]);
        assert!(!render(&plain, &RenderOptions::default()).contains('↑'));
    }

    #[test]
    fn a_row_says_in_the_table_when_its_median_is_not_to_be_trusted() {
        let mut records = vec![
            record(1, "=", Some(1.0)),
            record(2, "=", Some(1_000.0)),
            record(3, ">", Some(10_000.0)),
            record(4, ">", Some(10_000.0)),
        ];
        records.push(with(record(5, "=", None), |r| {
            r.activity_comment = Some("Inactive".to_string());
            r.value = None;
            r.relation = Relation::parse(None);
        }));
        let text = render(&report_from(records), &RenderOptions::default());
        let row = text
            .lines()
            .find(|line| line.contains("ABL1"))
            .expect("the row");
        assert!(row.contains('½'), "the biased median is marked: {row}");
        assert!(row.contains('↔'), "the wide spread is marked: {row}");
        assert!(row.contains("¬1"), "the inactive record is counted: {row}");
        assert!(
            text.contains("½ fewer than half the records gave a measurable number"),
            "the legend explains it:\n{text}"
        );
        assert!(text.contains("¬n reported inactive"), "{text}");
    }

    #[test]
    fn the_confidence_column_is_there_only_when_it_was_asked_for() {
        let mut report = report_from(vec![record(1, "=", Some(10.0))]);
        let plain = render(&report, &RenderOptions::default());
        assert!(!plain.contains("CONF"), "off by default:\n{plain}");

        report.analysis.groups[0].confidence = Some(
            crate::analysis::ConfidenceSummary::from_scores(&[4, 9, 9], 1),
        );
        let text = render(&report, &RenderOptions::default());
        let row = text
            .lines()
            .find(|line| line.contains("ABL1"))
            .expect("the row");
        assert!(row.contains("4-9"), "lowest and median: {row}");
        assert!(
            text.contains("CONF   ChEMBL's own confidence"),
            "the legend explains it:\n{text}"
        );

        // A score ChEMBL does not give is shown as unknown, not as a low one.
        report.analysis.groups[0].confidence =
            Some(crate::analysis::ConfidenceSummary::from_scores(&[], 2));
        let text = render(&report, &RenderOptions::default());
        let row = text
            .lines()
            .find(|line| line.contains("ABL1"))
            .expect("the row");
        assert!(row.contains('?'), "{row}");
    }

    fn table(report: &Report, width: Option<usize>) -> Vec<String> {
        let options = RenderOptions {
            width,
            ..RenderOptions::default()
        };
        let text = render(report, &options);
        let start = text.find("TARGET  ").expect("a table");
        let lines = text[start..].lines().take_while(|line| !line.is_empty());
        lines.map(str::to_string).collect()
    }

    #[test]
    fn the_table_fits_the_terminal_by_shortening_names_only() {
        let report = wide_report();
        let full = table(&report, None);
        let widest = |lines: &[String]| lines.iter().map(|l| l.chars().count()).max();
        assert!(widest(&full) > Some(150));
        assert_eq!(table(&report, Some(300)), full, "there is room for it all");

        for width in [150, 130, 115] {
            let fitted = table(&report, Some(width));
            assert!(widest(&fitted) <= Some(width), "{width}: {fitted:#?}");
            // Everything from the assay type on is a number or a code.
            let numbers = |line: &String| -> Vec<String> {
                let cells: Vec<&str> = line.split("  ").filter(|c| !c.is_empty()).collect();
                cells[3..].iter().map(|c| c.trim().to_string()).collect()
            };
            for (short, long) in fitted.iter().zip(&full).skip(1) {
                assert_eq!(numbers(short), numbers(long), "{width}");
                assert!(short.contains("CHEMBL1862"), "{short}");
            }
            let text = fitted.join("\n");
            assert!(text.contains("(T315I)") && text.contains("(E255K)"));
        }

        // Too narrow for the numbers alone: still never cut.
        let narrow = table(&report, Some(20)).join("\n");
        assert!(
            narrow.contains("123456789") || narrow.contains("e8"),
            "{narrow}"
        );
    }

    #[test]
    fn control_characters_from_the_data_never_reach_the_terminal() {
        let evil = "a\u{1b}]0;title\u{7}\u{9b}2J\r\nFAKE\tb";
        let mut evil_target = target(evil, evil);
        evil_target.organism = Some(evil.to_string());
        let nasty = with(record(1, "=", Some(40.0)), |r| {
            r.molecule_chembl_id = evil.to_string();
            r.assay_chembl_id = Some(evil.to_string());
            r.assay_variant_mutation = Some(evil.to_string());
            r.units = Some(evil.to_string());
            r.standard_type = "Ki".to_string();
            r.target = evil_target;
        });
        let clean = report_from(vec![with(record(1, "=", Some(40.0)), |r| {
            r.standard_type = "Ki".to_string();
            r.molecule_chembl_id = "x".to_string();
            r.assay_variant_mutation = Some("x".to_string());
        })]);
        let mut report = report_from(vec![nasty]);
        report.compound.pref_name = Some(evil.to_string());
        report.compound.molecule_type = Some(evil.to_string());
        report.compound.properties.full_molformula = Some(evil.to_string());
        report.provenance.chembl_release = Some(evil.to_string());
        report.warnings = vec![evil.to_string()];
        let options = RenderOptions {
            show_records: true,
            ..RenderOptions::default()
        };
        let text = render(&report, &options);
        assert!(
            !text.contains(|c: char| c.is_control() && c != '\n'),
            "{text:?}"
        );
        assert!(!text.lines().any(|line| line.starts_with("FAKE")), "{text}");
        assert!(text.contains("a\u{fffd}]0;title"), "marked, not hidden");
        // One line more than the clean report and its blank line: the warning.
        let lines = render(&clean, &options).lines().count();
        assert_eq!(text.lines().count(), lines + 2, "{text}");
    }

    #[test]
    fn the_question_mark_flag_covers_approximate_values_too() {
        let text = render(
            &report_from(vec![record(1, "~", Some(40.0))]),
            &RenderOptions::default(),
        );
        assert!(text.contains("?1"), "{text}");
        assert!(
            text.contains("?n relation missing or approximate (~)"),
            "{text}"
        );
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
