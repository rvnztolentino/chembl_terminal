//! Drawing the explorer. Reads [`Explorer`] and writes to a frame; the only
//! state it changes is scroll positions, which depend on the screen size.

use std::time::Duration;

use ratatui::Frame;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Style, Stylize};
use ratatui::text::{Line, Span, Text};
use ratatui::widgets::{Block, Cell, Clear, List, ListItem, ListState, Paragraph, Row, Table};

use super::state::{Explorer, FilterItem, Screen};
use crate::analysis::{
    ActivityGroup, CensoredPolicy, GroupRecord, POTENTIAL_DUPLICATE, Scale, Section,
};
use crate::app::TargetProteinInfo;
use crate::protein::{Substitution, short_description, split_variant};
use crate::ui::text::flags;
use crate::ui::{assay_code, assay_name, exact_value, target_label};
use crate::uniprot;
use crate::util::{canonical_activity_type, format_age, format_value, now_unix, truncate};
use crate::{
    CITATION_DATABASE, CITATION_PRIMARY, CITATION_WEB_SERVICES, LICENSE_NAME, LICENSE_URL,
};

/// Below this the numbers would no longer fit beside their sample size and
/// spread, so nothing is drawn rather than something misleading.
pub const MIN_WIDTH: u16 = 72;
pub const MIN_HEIGHT: u16 = 20;

/// From this width the full range gets its own column.
const WIDE: u16 = 136;

const WARNING: Style = Style::new().fg(Color::Yellow);
const SELECTED: Style = Style::new().reversed();

/// How much of UniProt's description the protein screen shows by default.
const DESCRIPTION_CHARS: usize = 300;

/// A residue the selected row's own mutant replaces.
const SITE_HERE: Style = Style::new().reversed().bold();
/// A residue some other mutant in these records replaces.
const SITE_OTHER: Style = Style::new().bold().underlined();

pub fn draw_loading(frame: &mut Frame, query: &str, message: &str, elapsed: Duration) {
    let lines = vec![
        Line::from(format!("Loading {query}")).bold(),
        Line::from(""),
        Line::from(message.to_string()),
        Line::from(format!(
            "{} s · large compounds can take over a minute",
            elapsed.as_secs()
        ))
        .dim(),
        Line::from(""),
        Line::from("q quit").dim(),
    ];
    let area = frame
        .area()
        .centered_vertically(Constraint::Length(lines.len() as u16));
    frame.render_widget(Paragraph::new(lines).centered(), area);
}

pub fn draw(frame: &mut Frame, explorer: &mut Explorer) {
    let area = frame.area();
    if area.width < MIN_WIDTH || area.height < MIN_HEIGHT {
        let text = format!(
            "This window is too small.\nMake it at least {MIN_WIDTH}×{MIN_HEIGHT} (now {}×{}).\nq quit",
            area.width, area.height
        );
        frame.render_widget(Paragraph::new(text), area);
        return;
    }

    match explorer.base_screen() {
        Screen::Protein => draw_protein(frame, area, explorer),
        Screen::Details => draw_details(frame, area, explorer),
        base => {
            draw_results(frame, area, explorer);
            if base == Screen::Filters {
                draw_filters(frame, area, explorer);
            }
        }
    }
    if explorer.screen == Screen::Help {
        draw_help(frame, area, explorer);
    }
}

// ---------------------------------------------------------------- results

fn draw_results(frame: &mut Frame, area: Rect, explorer: &mut Explorer) {
    let width = usize::from(area.width);
    let mut header = title_lines(explorer, width);
    header.extend(
        wrap_parts(&filter_parts(explorer), " │ ", width)
            .into_iter()
            .map(Line::from),
    );
    header.extend(
        wrap_parts(&count_parts(explorer), " · ", width)
            .into_iter()
            .map(|line| Line::from(line).dim()),
    );
    let mut footer = if explorer.screen == Screen::Search {
        vec![Line::from(vec![
            "Search target, mutant or ID: ".into(),
            explorer.search.clone().bold(),
            "█".into(),
            "   Enter keep · Esc clear".dim(),
        ])]
    } else {
        key_lines(
            &[
                "↑↓ move",
                "Enter details",
                "/ search",
                "p protein",
                "f filters",
                "s sort",
                "r reset",
                "? help",
                "q quit",
            ],
            width,
        )
    };
    // The filter menu shows its own messages.
    if explorer.screen == Screen::Results
        && let Some(message) = explorer.message
    {
        footer.insert(0, Line::from(message).style(WARNING));
    }

    // Warnings get what the table and the row below it can spare, and always
    // at least one line.
    let taken = header.len() + footer.len() + 4 + 6;
    let room = usize::from(area.height)
        .saturating_sub(taken)
        .clamp(1, usize::from(area.height / 4));
    header.extend(warning_lines(explorer, width, room));

    let [header_area, table_area, selected_area, footer_area] = Layout::vertical([
        Constraint::Length(header.len() as u16),
        Constraint::Min(4),
        Constraint::Length(4),
        Constraint::Length(footer.len() as u16),
    ])
    .areas(area);

    frame.render_widget(Paragraph::new(header), header_area);
    frame.render_widget(Paragraph::new(footer), footer_area);
    draw_groups(frame, table_area, explorer);
    draw_selected(frame, selected_area, explorer);
}

fn title_lines(explorer: &Explorer, width: usize) -> Vec<Line<'static>> {
    let compound = &explorer.loaded.compound;
    let provenance = &explorer.loaded.provenance;
    let age = (now_unix() - provenance.fetched_at).max(0);
    let parts = [
        compound.display_name().to_string(),
        compound.chembl_id.clone(),
        provenance
            .chembl_release
            .clone()
            .unwrap_or_else(|| "release not reported".to_string()),
        provenance.source.label().to_string(),
        format!("fetched {}", format_age(age)),
    ];
    wrap_parts(&parts, " · ", width)
        .into_iter()
        .map(|line| Line::from(line).bold())
        .collect()
}

/// Every filter in force, always on screen.
fn filter_parts(explorer: &Explorer) -> Vec<String> {
    let filters = &explorer.filters;
    let types: Vec<String> = filters
        .activity_types
        .iter()
        .map(|t| canonical_activity_type(t))
        .collect();
    let assays: Vec<&str> = filters.assay_types.iter().map(assay_code).collect();
    let mut parts = vec![
        format!("Type: {}", types.join(" ")),
        format!(
            "Assay: {}",
            if assays.is_empty() {
                "all".to_string()
            } else {
                assays.join(" ")
            }
        ),
        format!("Organism: {}", filters.organism.as_deref().unwrap_or("all")),
        format!(
            "Bounds: {}",
            match filters.censored {
                CensoredPolicy::Flag => "flagged, not averaged",
                CensoredPolicy::Drop => "dropped",
                CensoredPolicy::Only => "only these",
            }
        ),
        format!(
            "ChEMBL warnings: {}",
            if filters.include_validity_flagged {
                "in medians"
            } else {
                "not in medians"
            }
        ),
        format!(
            "Duplicates: {}",
            if filters.include_potential_duplicates {
                "in medians"
            } else {
                "not in medians"
            }
        ),
    ];
    if !explorer.search.trim().is_empty() {
        parts.push(format!(
            "Search: \"{}\" hides {} of {} rows",
            explorer.search.trim(),
            explorer.hidden_by_search(),
            explorer.analysis.groups.len()
        ));
    }
    parts.push(format!("Sort: {}", explorer.sort.label()));
    parts
}

/// What was read, and what is not in the medians.
fn count_parts(explorer: &Explorer) -> Vec<String> {
    let counts = &explorer.analysis.counts;
    let total = |of: fn(&ActivityGroup) -> usize| -> usize {
        explorer.analysis.groups.iter().map(of).sum()
    };
    let mut parts = vec![
        format!("{} records", counts.fetched),
        format!("{} removed by filters", counts.fetched - counts.kept),
        format!("{} rows", explorer.analysis.groups.len()),
    ];
    for (n, label) in [
        (total(|g| g.n_censored), "bounds"),
        (total(|g| g.n_missing_value), "without a value"),
        (total(|g| g.n_unknown_relation), "without a usable relation"),
        (total(|g| g.n_validity_flagged), "with a ChEMBL warning"),
        (total(|g| g.n_potential_duplicate), "potential duplicates"),
        (total(|g| g.n_other_form), "on another form"),
    ] {
        if n > 0 {
            parts.push(format!("{n} {label}"));
        }
    }
    parts
}

fn warning_lines(explorer: &Explorer, width: usize, room: usize) -> Vec<Line<'static>> {
    let mut lines: Vec<String> = explorer
        .loaded
        .warnings
        .iter()
        .flat_map(|warning| wrap_text(&format!("! {warning}"), width))
        .collect();
    if lines.len() > room {
        lines.truncate(room.saturating_sub(1));
        lines.push("! More warnings about these records: press ?".to_string());
    }
    lines
        .into_iter()
        .map(|line| Line::from(line).style(WARNING))
        .collect()
}

/// The text of one results row, before it is fitted to the screen.
struct GroupCells {
    organism: String,
    /// What ChEMBL calls the target, in a few characters.
    target_kind: String,
    kind: String,
    unit: String,
    n: String,
    median: String,
    iqr: String,
    range: String,
    flags: String,
}

impl GroupCells {
    fn new(group: &ActivityGroup) -> Self {
        let (n, median, iqr, range) = match &group.summary {
            Some(s) if s.has_spread() => (
                s.n.to_string(),
                format_value(s.median),
                format!("{}–{}", format_value(s.q1), format_value(s.q3)),
                format!("{}–{}", format_value(s.min), format_value(s.max)),
            ),
            Some(s) => (
                s.n.to_string(),
                format_value(s.median),
                "no spread".to_string(),
                "no spread".to_string(),
            ),
            None => ("0".to_string(), "—".into(), "—".into(), "—".into()),
        };
        Self {
            organism: group.key.target.organism_label().to_string(),
            target_kind: group.target_kind.short().to_string(),
            kind: canonical_activity_type(&group.key.standard_type),
            unit: group.key.units.as_deref().unwrap_or("none").to_string(),
            n,
            median,
            iqr,
            range,
            flags: flags(group),
        }
    }
}

fn draw_groups(frame: &mut Frame, area: Rect, explorer: &mut Explorer) {
    let position = explorer.table.selected().map_or(0, |i| i + 1);
    let block = Block::new()
        .borders(ratatui::widgets::Borders::TOP)
        .title(format!(" row {position} of {} ", explorer.rows.len()));
    let inner = block.inner(area);
    frame.render_widget(block, area);

    if explorer.rows.is_empty() {
        let text = if explorer.loaded.records.is_empty() {
            "ChEMBL has no Ki, Kd, IC50 or EC50 records for this compound."
        } else {
            "No rows match these filters and this search. Press r to reset them."
        };
        frame.render_widget(Paragraph::new(text), inner);
        return;
    }
    explorer.page = usize::from(inner.height.saturating_sub(1)).max(1);

    let groups: Vec<&ActivityGroup> = explorer
        .rows
        .iter()
        .map(|&i| &explorer.analysis.groups[i])
        .collect();
    let cells: Vec<GroupCells> = groups.iter().map(|g| GroupCells::new(g)).collect();

    let wide = inner.width >= WIDE;
    // Numbers are never cut short; the names give way instead.
    // The kind only earns a column in a wide window; the selected row and
    // the help name it whatever the width, and the sections are ordered by
    // it either way.
    let target_kind = if wide {
        widest(&cells, "KIND", 6, |c| &c.target_kind)
    } else {
        0
    };
    let kind = widest(&cells, "TYPE", 8, |c| &c.kind);
    let unit = widest(&cells, "UNIT", if wide { 14 } else { 7 }, |c| &c.unit);
    let n = widest(&cells, "N", usize::MAX, |c| &c.n);
    let median = widest(&cells, "MEDIAN", usize::MAX, |c| &c.median);
    let iqr = widest(&cells, "IQR", usize::MAX, |c| &c.iqr);
    let range = widest(&cells, "RANGE", usize::MAX, |c| &c.range);
    let mut flag = widest(&cells, "FLAGS", if wide { 24 } else { 10 }, |c| &c.flags);
    let mut organism = widest(&cells, "ORGANISM", if wide { 24 } else { 11 }, |c| {
        &c.organism
    });

    // When space is short, names and flags shrink so the numbers stay whole.
    // The selected row spells out whatever was shortened.
    let mut numbers = kind + unit + n + median + iqr + 5;
    if wide {
        numbers += range + target_kind + 1;
    }
    let gaps = if wide { 10 } else { 8 };
    let spare = usize::from(inner.width).saturating_sub(2 + gaps + numbers);
    while organism + flag + 10 > spare && organism > 8 {
        organism -= 1;
    }
    while organism + flag + 10 > spare && flag > 5 {
        flag -= 1;
    }
    let target = spare.saturating_sub(organism + flag);

    let mut fixed = vec![organism];
    if wide {
        fixed.push(target_kind);
    }
    fixed.extend([5, kind, unit, n, median, iqr]);
    if wide {
        fixed.push(range);
    }
    fixed.push(flag);

    let mut widths = vec![Constraint::Length(target as u16)];
    widths.extend(fixed.iter().map(|&w| Constraint::Length(w as u16)));

    let mut titles = vec![Cell::from("TARGET"), Cell::from("ORGANISM")];
    if wide {
        titles.push(Cell::from("KIND"));
    }
    titles.extend([
        Cell::from("ASSAY"),
        Cell::from("TYPE"),
        Cell::from("UNIT"),
        right("N"),
        right("MEDIAN"),
        right("IQR"),
    ]);
    if wide {
        titles.push(right("RANGE"));
    }
    titles.push(Cell::from("FLAGS"));

    let rows = groups.iter().zip(&cells).map(|(group, c)| {
        let mut row = vec![
            Cell::from(target_label(&group.key, target)),
            Cell::from(truncate(&c.organism, organism)),
        ];
        if wide {
            row.push(Cell::from(truncate(&c.target_kind, target_kind)));
        }
        row.extend([
            Cell::from(assay_code(&group.key.assay_type).to_string()),
            Cell::from(truncate(&c.kind, kind)),
            Cell::from(truncate(&c.unit, unit)),
            right(&c.n),
            right(&c.median),
            right(&c.iqr),
        ]);
        if wide {
            row.push(right(&c.range));
        }
        row.push(Cell::from(truncate(&c.flags, flag)));
        Row::new(row)
    });

    let table = Table::new(rows, widths)
        .header(Row::new(titles).bold())
        .column_spacing(1)
        .row_highlight_style(SELECTED)
        .highlight_symbol("▶ ");
    frame.render_stateful_widget(table, inner, &mut explorer.table);
}

fn draw_selected(frame: &mut Frame, area: Rect, explorer: &Explorer) {
    let block = Block::new()
        .borders(ratatui::widgets::Borders::TOP)
        .title(" selected row ");
    let width = usize::from(area.width);
    let lines = match explorer.selected_group() {
        None => Vec::new(),
        Some(group) => {
            let target = &group.key.target;
            let rest = format!(
                " · {} · {} · {} · assay {}",
                target.chembl_id,
                target.organism_label(),
                group.target_kind.label(),
                assay_name(&group.key.assay_type)
            );
            let room = width.saturating_sub(rest.chars().count()).max(10);
            vec![
                Line::from(vec![target_label(&group.key, room).bold(), rest.into()]),
                Line::from(summary_sentence(group)),
                Line::from(caveats(group)).dim(),
            ]
        }
    };
    frame.render_widget(Paragraph::new(lines).block(block), area);
}

/// The median with its sample size and spread, in words.
fn summary_sentence(group: &ActivityGroup) -> String {
    let kind = canonical_activity_type(&group.key.standard_type);
    let unit = group.key.units.as_deref().unwrap_or("(no unit)");
    match &group.summary {
        Some(s) if s.has_spread() => format!(
            "{kind} median {} {unit} from {} values · IQR {}–{} · range {}–{}",
            format_value(s.median),
            s.n,
            format_value(s.q1),
            format_value(s.q3),
            format_value(s.min),
            format_value(s.max)
        ),
        Some(s) => format!(
            "{kind} {} {unit} · a single value, so there is no spread",
            format_value(s.median)
        ),
        None => format!(
            "{kind} in {unit} · no median: {}",
            group
                .no_summary_because
                .map_or("no reason recorded", |why| why.describe())
        ),
    }
}

fn caveats(group: &ActivityGroup) -> String {
    let mut parts = vec![format!("{} records", group.n_records)];
    // First, because this line is cut off where the window ends.
    if group.key.is_reciprocal() {
        parts.push("reciprocal unit: larger usually means tighter binding".to_string());
    }
    match &group.summary {
        Some(s) if s.has_spread() && s.scale == Scale::Log => parts.push("log scale".to_string()),
        Some(s) if s.has_spread() => parts.push("linear scale".to_string()),
        _ => {}
    }
    parts.extend(group.missing_note());
    if group.section != Section::Proteins {
        parts.push(group.section.describe().to_string());
    }
    if group.median_is_from_a_minority() {
        parts.push(
            "the median is from the measurable minority of these records, so it reads more potent than the row"
                .to_string(),
        );
    }
    if group.is_too_wide() {
        parts.push(
            "too widely spread for a median: usually pooled assay formats or conditions"
                .to_string(),
        );
    }
    if let Some(pchembl) = group.median_pchembl {
        parts.push(format!(
            "median pChEMBL {pchembl:.2} from {} ChEMBL value(s)",
            group.n_pchembl
        ));
    }
    if group.key.is_unspecified_mutant() {
        parts.push("ChEMBL does not say which mutant, so these may differ".to_string());
    }
    parts.join(" · ")
}

// ---------------------------------------------------------------- details

fn draw_details(frame: &mut Frame, area: Rect, explorer: &mut Explorer) {
    let width = usize::from(area.width);
    let Some(group) = explorer.selected_group() else {
        return;
    };
    let target = &group.key.target;
    let mut header: Vec<Line> = wrap_text(
        &format!(
            "{} · {}",
            target_label(&group.key, usize::MAX),
            target.chembl_id
        ),
        width,
    )
    .into_iter()
    .take(3)
    .map(|line| Line::from(line).bold())
    .collect();
    header.push(Line::from(format!(
        "{} · {} · assay {}",
        target.organism_label(),
        group.target_kind.label(),
        assay_name(&group.key.assay_type)
    )));
    header.push(Line::from(summary_sentence(group)));
    header.push(Line::from(caveats(group)).dim());
    let unit = group.key.units.as_deref().unwrap_or("no unit").to_string();

    let rows = explorer.detail_rows();
    let counted = rows.iter().filter(|row| row.excluded.is_none()).count();
    let selected = explorer.details.selected().unwrap_or(0);
    let note: Vec<Line> = rows.get(selected).map_or_else(Vec::new, |row| {
        wrap_text(&record_note(row), width)
            .into_iter()
            .take(3)
            .map(Line::from)
            .collect()
    });

    let footer = key_lines(
        &["↑↓ move", "p protein", "Esc back", "? help", "q quit"],
        width,
    );
    let [header_area, table_area, note_area, footer_area] = Layout::vertical([
        Constraint::Length(header.len() as u16),
        Constraint::Min(4),
        Constraint::Length(4),
        Constraint::Length(footer.len() as u16),
    ])
    .areas(area);

    let block = Block::new()
        .borders(ratatui::widgets::Borders::TOP)
        .title(format!(
            " {} records · ✓ {counted} counted in the median · – {} left out ",
            rows.len(),
            rows.len() - counted
        ));
    let inner = block.inner(table_area);
    let page = usize::from(inner.height.saturating_sub(1)).max(1);

    let values: Vec<String> = rows.iter().map(|row| exact_value(row.record)).collect();
    let value_title = format!("VALUE ({unit})");
    let value_width = values
        .iter()
        .map(|v| v.chars().count())
        .chain([value_title.chars().count()])
        .max()
        .unwrap_or(5);
    let table_rows: Vec<Row> = rows
        .iter()
        .zip(&values)
        .map(|(row, value)| {
            let record = row.record;
            let missing = "—".to_string();
            Row::new(vec![
                Cell::from(if row.excluded.is_none() { "✓" } else { "–" }),
                right(value),
                Cell::from(
                    record
                        .document_year
                        .map_or(missing.clone(), |y| y.to_string()),
                ),
                Cell::from(record.activity_id.to_string()),
                Cell::from(record.assay_chembl_id.clone().unwrap_or(missing)),
                Cell::from(row_flags(row)),
            ])
        })
        .collect();
    let table = Table::new(
        table_rows,
        [
            Constraint::Length(1),
            Constraint::Length(value_width as u16),
            Constraint::Length(4),
            Constraint::Length(11),
            Constraint::Length(13),
            Constraint::Min(10),
        ],
    )
    .header(
        Row::new(vec![
            Cell::from(""),
            right(&value_title),
            Cell::from("YEAR"),
            Cell::from("ACTIVITY ID"),
            Cell::from("ASSAY"),
            Cell::from("NOTES"),
        ])
        .bold(),
    )
    .column_spacing(2)
    .row_highlight_style(SELECTED)
    .highlight_symbol("▶ ");

    frame.render_widget(Paragraph::new(header), header_area);
    frame.render_widget(block, table_area);
    frame.render_widget(
        Paragraph::new(note).block(
            Block::new()
                .borders(ratatui::widgets::Borders::TOP)
                .title(" selected record "),
        ),
        note_area,
    );
    frame.render_widget(Paragraph::new(footer), footer_area);
    frame.render_stateful_widget(table, inner, &mut explorer.details);
    explorer.page = page;
}

/// Short notes for the table row.
fn row_flags(row: &GroupRecord<'_>) -> String {
    let record = row.record;
    let mut parts: Vec<String> = row.excluded.iter().map(|r| r.to_string()).collect();
    if row.excluded.is_none() && record.data_validity_comment.is_some() {
        parts.push("ChEMBL data-validity warning".to_string());
    }
    if record.potential_duplicate && row.excluded != Some(POTENTIAL_DUPLICATE) {
        parts.push(POTENTIAL_DUPLICATE.to_string());
    }
    parts.join(" · ")
}

/// Everything ChEMBL says about the selected record.
fn record_note(row: &GroupRecord<'_>) -> String {
    let record = row.record;
    let mut parts = vec![match row.excluded {
        None => "Counted in the median".to_string(),
        Some(reason) => format!("Left out of the median: {reason}"),
    }];
    parts.push(match record.molecule_chembl_id.as_str() {
        "" => "tested form not recorded".to_string(),
        form => format!("tested as {form}"),
    });
    if let Some(comment) = &record.data_validity_comment {
        parts.push(format!("ChEMBL warning: {comment}"));
    }
    if record.potential_duplicate && row.excluded != Some(POTENTIAL_DUPLICATE) {
        parts.push("ChEMBL marks it a potential duplicate".to_string());
    }
    if let Some(text) = &record.text_value {
        parts.push(format!("text value: {text}"));
    }
    if let Some(comment) = &record.activity_comment {
        parts.push(format!("comment: {comment}"));
    }
    if let Some(document) = &record.document_chembl_id {
        parts.push(format!("document {document}"));
    }
    parts.join(" · ")
}

// ---------------------------------------------------------------- protein

fn draw_protein(frame: &mut Frame, area: Rect, explorer: &mut Explorer) {
    let footer = key_lines(
        &["↑↓ scroll", "m description", "Esc back", "? help", "q quit"],
        usize::from(area.width),
    );
    let [body_area, footer_area] =
        Layout::vertical([Constraint::Min(3), Constraint::Length(footer.len() as u16)]).areas(area);

    let lines = protein_lines(explorer, usize::from(body_area.width));
    let page = usize::from(body_area.height).max(1);
    explorer.page = page;
    explorer.protein_scroll = explorer
        .protein_scroll
        .min(lines.len().saturating_sub(page));
    let shown: Vec<Line> = lines
        .into_iter()
        .skip(explorer.protein_scroll)
        .take(page)
        .collect();
    frame.render_widget(Paragraph::new(shown), body_area);
    frame.render_widget(Paragraph::new(footer), footer_area);
}

/// The whole protein screen as lines, so scrolling can stop at the end.
fn protein_lines(explorer: &Explorer, width: usize) -> Vec<Line<'static>> {
    let wrapped = |text: &str| -> Vec<Line<'static>> {
        wrap_text(text, width).into_iter().map(Line::from).collect()
    };
    let target = explorer
        .protein_target
        .clone()
        .unwrap_or_else(|| "this target".to_string());

    if explorer.protein_is_loading() {
        return wrapped(&format!(
            "Looking up the protein for {target} in ChEMBL, then its sequence in UniProt…"
        ));
    }
    if let Some(error) = explorer.protein_error() {
        let mut lines = vec![Line::from(format!("The protein for {target} is not shown.")).bold()];
        lines.extend(wrapped(error).into_iter().map(|line| line.style(WARNING)));
        return lines;
    }
    let Some(info) = explorer.protein_info() else {
        return wrapped("No protein has been looked up yet. Press Esc, then p on a row.");
    };

    let mut lines: Vec<Line<'static>> = Vec::new();
    let mut parts = vec![
        info.target.display_name().to_string(),
        info.target.chembl_id.clone(),
        info.target.organism_label().to_string(),
    ];
    if let Some(kind) = &info.target_type {
        parts.push(kind.clone());
    }
    lines.extend(
        wrap_parts(&parts, " · ", width)
            .into_iter()
            .map(|line| Line::from(line).bold()),
    );
    lines.push(
        Line::from(format!(
            "Protein data: {} · fetched {}",
            info.source.label(),
            format_age((now_unix() - info.fetched_at).max(0))
        ))
        .dim(),
    );
    for warning in &info.warnings {
        lines.extend(
            wrapped(&format!("! {warning}"))
                .into_iter()
                .map(|line| line.style(WARNING)),
        );
    }

    if info.proteins.is_empty() {
        lines.push(Line::from(""));
        lines.extend(
            wrapped(&format!(
                "ChEMBL records no protein for this target, so there is no sequence to show. Target type: {}.",
                info.target_type.as_deref().unwrap_or("not reported")
            ))
            .into_iter()
            .map(|line| line.style(WARNING)),
        );
    }

    let selected = explorer.selected_variant().map(str::to_string);
    for protein in &info.proteins {
        lines.push(Line::from(""));
        lines.extend(protein_block(
            protein,
            selected.as_deref(),
            explorer.whole_description,
            width,
        ));
    }

    for accession in &info.unknown_accessions {
        lines.push(Line::from(""));
        lines.extend(
            wrapped(&format!(
                "UniProt returned no entry for {accession}, which ChEMBL names for this target, so its sequence is not shown."
            ))
            .into_iter()
            .map(|line| line.style(WARNING)),
        );
    }
    if !info.unattributed.is_empty() {
        lines.push(Line::from(""));
        lines.extend(
            wrapped(&format!(
                "Not placed on any sequence above, because ChEMBL does not say which protein was mutated: {}.",
                info.unattributed.join(", ")
            ))
            .into_iter()
            .map(|line| line.style(WARNING)),
        );
    }

    if info.proteins.is_empty() {
        // Nothing here came from UniProt, so nothing is credited to it.
        return lines;
    }
    lines.push(Line::from(""));
    lines.extend(
        wrapped(&format!(
            "Sequence and description from UniProt{}, {}, {}. Cite: {}",
            info.uniprot_release()
                .map(|release| format!(" release {release}"))
                .unwrap_or_default(),
            uniprot::LICENSE_NAME,
            uniprot::LICENSE_URL,
            uniprot::CITATION
        ))
        .into_iter()
        .map(|line| line.dim()),
    );
    lines
}

/// One protein: what it is, what it does, and its marked-up sequence.
fn protein_block(
    protein: &TargetProteinInfo,
    selected_variant: Option<&str>,
    whole_description: bool,
    width: usize,
) -> Vec<Line<'static>> {
    let entry = &protein.entry;
    let mut lines: Vec<Line<'static>> = Vec::new();

    let mut heading = vec![entry.short_label().to_string()];
    if entry.display_name() != entry.short_label() {
        heading.push(entry.display_name().to_string());
    }
    lines.extend(
        wrap_parts(&heading, " · ", width)
            .into_iter()
            .map(|line| Line::from(line).bold()),
    );

    let mut facts = vec![
        format!("UniProt {}", entry.accession),
        if entry.reviewed {
            "reviewed (Swiss-Prot)".to_string()
        } else {
            "unreviewed (TrEMBL), so its description is predicted".to_string()
        },
        format!("{} residues", entry.length()),
    ];
    if let Some(organism) = &entry.organism {
        facts.push(organism.clone());
    }
    if let Some(relationship) = &protein.relationship {
        facts.push(relationship.clone());
    }
    lines.extend(wrap_parts(&facts, " · ", width).into_iter().map(Line::from));

    match &entry.function {
        Some(function) => {
            // UniProt's description runs to paragraphs; the opening sentences
            // are what a results screen can carry, and `m` shows the rest.
            let (text, shortened) = if whole_description {
                (crate::protein::strip_citations(function), false)
            } else {
                short_description(function, DESCRIPTION_CHARS)
            };
            lines.extend(
                wrap_text(&format!("What it does: {text}"), width)
                    .into_iter()
                    .map(Line::from),
            );
            if shortened {
                lines.push(
                    Line::from("Press m for UniProt's full description of this protein.").dim(),
                );
            }
        }
        None => lines.push(Line::from(format!(
            "UniProt gives no description of what {} does.",
            entry.short_label()
        ))),
    }

    // Which residues are marked, and which of them are this row's own.
    let here: Vec<Substitution> = selected_variant
        .map(|variant| {
            split_variant(variant)
                .iter()
                .filter_map(|part| Substitution::parse(part))
                .collect()
        })
        .unwrap_or_default();
    let mine: Vec<usize> = protein
        .mutations
        .placed
        .iter()
        .filter(|site| here.contains(site))
        .map(|site| site.position)
        .collect();

    lines.push(Line::from(""));
    if protein.mutations.is_empty() {
        lines.push(Line::from(
            "No mutant of this protein appears in these records.",
        ));
    } else {
        if !protein.mutations.placed.is_empty() {
            let marked: Vec<String> = protein
                .mutations
                .placed
                .iter()
                .map(|site| format!("{} ({})", site.label, site.position))
                .collect();
            lines.extend(
                wrap_text(
                    &format!(
                        "Mutated residues marked below ({}): {}",
                        protein.mutations.placed.len(),
                        marked.join(" · ")
                    ),
                    width,
                )
                .into_iter()
                .map(Line::from),
            );
        }
        for unplaced in &protein.mutations.unplaced {
            lines.extend(
                wrap_text(&format!("Not marked — {}", unplaced.describe()), width)
                    .into_iter()
                    .map(|line| Line::from(line).style(WARNING)),
            );
        }
    }

    if !here.is_empty() {
        for site in &here {
            let text = if mine.contains(&site.position) {
                format!("This row's mutant — {}", site.describe())
            } else {
                format!(
                    "This row's mutant — {}, which is not marked on this sequence",
                    site.describe()
                )
            };
            lines.extend(
                wrap_text(&text, width)
                    .into_iter()
                    .map(|line| Line::from(line).bold()),
            );
        }
    }

    if entry.sequence.is_empty() {
        lines.push(Line::from("UniProt returned no sequence for this entry.").style(WARNING));
        return lines;
    }

    lines.push(Line::from(""));
    // The sequence is UniProt's reference, not the mutant's own: what is
    // marked is the residue each mutant replaces.
    let legend = if mine.is_empty() {
        concat!(
            "UniProt's sequence, not a mutant's own. Residues replaced by the mutants ",
            "in these records are bold and underlined:"
        )
    } else {
        concat!(
            "UniProt's sequence, not the mutant's own. The residue this row's mutant ",
            "replaces is highlighted; those the other mutants replace are bold and ",
            "underlined:"
        )
    };
    lines.extend(wrap_text(legend, width).into_iter().map(Line::from));
    lines.extend(sequence_lines(
        &protein.mutations.positions(),
        &mine,
        entry,
        width,
    ));
    lines
}

/// The sequence in numbered rows, blocks of ten, with the mutated residues
/// styled. Positions are 1-based, as UniProt and ChEMBL both number them.
fn sequence_lines(
    marked: &[usize],
    here: &[usize],
    entry: &crate::uniprot::ProteinEntry,
    width: usize,
) -> Vec<Line<'static>> {
    const BLOCK: usize = 10;
    let gutter = entry.length().to_string().chars().count().max(4);
    // Each block costs ten residues and the space before it.
    let blocks = width.saturating_sub(gutter + 1) / (BLOCK + 1);
    let per_line = blocks.max(1) * BLOCK;

    let residues: Vec<char> = entry.sequence.chars().collect();
    let mut lines: Vec<Line<'static>> = Vec::new();
    for (row, chunk) in residues.chunks(per_line).enumerate() {
        let start = row * per_line;
        let mut spans = vec![Span::from(format!("{:>gutter$}", start + 1))];
        for (index, residue) in chunk.iter().enumerate() {
            let position = start + index + 1;
            if index % BLOCK == 0 {
                spans.push(Span::from(" "));
            }
            let span = Span::from(residue.to_string());
            spans.push(if here.contains(&position) {
                span.style(SITE_HERE)
            } else if marked.contains(&position) {
                span.style(SITE_OTHER)
            } else {
                span
            });
        }
        lines.push(Line::from(spans));
    }
    lines
}

// ---------------------------------------------------------------- filters

fn draw_filters(frame: &mut Frame, area: Rect, explorer: &mut Explorer) {
    let mut lines: Vec<ListItem> = Vec::new();
    let mut selected_line = 0;
    let mut heading = "";
    for (index, (item, count)) in explorer.items.iter().enumerate() {
        let (section, label, radio) = describe(item);
        if section != heading {
            heading = section;
            lines.push(ListItem::new(Line::from(section).bold()));
        }
        if explorer.menu.selected() == Some(index) {
            selected_line = lines.len();
        }
        let mark = match (radio, explorer.is_on(item)) {
            (true, true) => "(•)",
            (true, false) => "( )",
            (false, true) => "[x]",
            (false, false) => "[ ]",
        };
        lines.push(ListItem::new(format!("{mark} {label} ({count})")));
    }

    let height = (lines.len() as u16 + 4).min(area.height.saturating_sub(2));
    let popup = area.centered(Constraint::Length(64), Constraint::Length(height));
    let block = Block::bordered()
        .title(" Filters · (records) ")
        .title_bottom(" ↑↓ move · Space change · r reset · Esc close ");
    let inner = block.inner(popup);
    frame.render_widget(Clear, popup);
    frame.render_widget(block, popup);

    let [list_area, message_area] =
        Layout::vertical([Constraint::Min(1), Constraint::Length(1)]).areas(inner);
    explorer.page = usize::from(list_area.height).max(1);

    let mut state = ListState::default()
        .with_selected(Some(selected_line))
        .with_offset(explorer.menu.offset());
    let list = List::new(lines)
        .highlight_style(SELECTED)
        .highlight_symbol("▶ ")
        .scroll_padding(1);
    frame.render_stateful_widget(list, list_area, &mut state);
    *explorer.menu.offset_mut() = state.offset();

    if let Some(message) = explorer.message {
        frame.render_widget(Line::from(message).style(WARNING), message_area);
    }
}

/// Section, label, and whether it is one choice out of several.
fn describe(item: &FilterItem) -> (&'static str, String, bool) {
    match item {
        FilterItem::ActivityType(name) => ("Measurement type", name.clone(), false),
        FilterItem::AssayType(kind) => ("Assay type", assay_name(kind), false),
        FilterItem::Censored(policy) => (
            "Bounds ('>' and '<')",
            match policy {
                CensoredPolicy::Flag => "flag them, never average them",
                CensoredPolicy::Drop => "drop them",
                CensoredPolicy::Only => "show only these",
            }
            .to_string(),
            true,
        ),
        FilterItem::ValidityFlagged => (
            "Questionable records",
            "count records with a ChEMBL warning in medians".to_string(),
            false,
        ),
        FilterItem::Duplicates => (
            "Questionable records",
            "count potential duplicates in medians".to_string(),
            false,
        ),
        FilterItem::Organism(name) => (
            "Organism",
            name.clone().unwrap_or_else(|| "all".to_string()),
            true,
        ),
    }
}

// ---------------------------------------------------------------- help

const HELP: &[&str] = &[
    "# Keys",
    "↑ ↓ or j k        move",
    "PgUp PgDn         move a page",
    "g G or Home End   first or last row",
    "Enter             records behind the selected row",
    "p                 the protein behind the selected row, with its mutations marked",
    "m                 on the protein screen, UniProt's short or full description",
    "Esc               go back, or clear the search",
    "/                 search by target name, mutant or ChEMBL ID",
    "f                 filters",
    "s                 change the sort order",
    "r                 reset filters and search",
    "?                 open or close this help",
    "q                 quit",
    "",
    "# Sections",
    "Rows are ordered by what ChEMBL calls the target, shown in the KIND column.",
    "prot single protein, cplx one defined protein complex: potency at the named protein.",
    "chim chimeric protein, such as Bcr/Abl: potency at the fusion, not at either protein alone.",
    "fam protein family, cgrp group of complexes: the record does not say which member was",
    "measured.",
    "nucl nucleic acid, pnuc protein nucleic-acid complex, smol small molecule,",
    "sugar oligosaccharide, macro macromolecule, lipid, metal: potency at a molecular target",
    "that is not a single protein. Some entries name only the kind of molecule, not which one.",
    "cell org tiss subc pheno: a cell or organism readout, not a potency at a target. It depends",
    "on uptake, efflux, growth and anything else the cell does.",
    "unchk admet nonmol, unkn unknown to ChEMBL: ChEMBL has not tied these records to an",
    "identified molecular target.",
    "? the type was not looked up or ChEMBL reported none, other a type this tool does not",
    "recognise: the kind of evidence is unknown.",
    "A target's rows stay together, with Ki and Kd before IC50 and EC50.",
    "",
    "# Reading a row",
    "Each row is one target, assay type, measurement type and unit. These are never mixed.",
    "A value ChEMBL records with no unit keeps its own row (UNIT none), never counted in one",
    "that has a unit.",
    "Mutant forms have their own rows, named in brackets: Tyrosine-protein kinase ABL1 (T315I).",
    "(mutant?) means ChEMBL does not say which mutant, so such a row may mix several.",
    "No brackets means no mutant is recorded, which does not prove the normal form was used.",
    "MEDIAN summarises N separate exact values. It is not itself a measurement.",
    "IQR is the middle half of those values, and RANGE is the lowest to the highest.",
    "MEDIAN and IQR are calculated on a log scale for concentrations (Ki, Kd, IC50, EC50,",
    "Potency and similar), where halfway between 1 and 10000 is 100. Rows with a zero or",
    "negative value, and all other types, use a linear scale.",
    "Assay types: B binding, F functional, A ADMET, T toxicity, P physicochemical, U unassigned.",
    "A dash in ASSAY means ChEMBL records no assay type.",
    "IC50 and EC50 depend on the assay's own conditions: for a kinase on the ATP concentration",
    "(Cheng-Prusoff), for cells on seeding density and incubation time. Numbers from different",
    "papers are therefore not directly comparable. Ki and Kd do not depend on them.",
    "Km is a substrate constant, not inhibitor potency, and is never ranked with Ki.",
    "A row ChEMBL gives a pChEMBL value for shows its median pChEMBL in the selected-row line,",
    "as ChEMBL gives it; it is never computed here.",
    "ChEMBL's assay confidence score is a flag of the plain command,",
    "--assay-confidence, and is not fetched here.",
    "",
    "# The protein screen",
    "Press p on a row to see the protein ChEMBL names for that target.",
    "It shows UniProt's description, the sequence, and where the mutations sit on it.",
    "The sequence is UniProt's reference one, not the mutant's: what is marked is the residue",
    "each mutant replaces.",
    "A mutation is marked only where the sequence holds the residue ChEMBL names; any that",
    "does not agree is listed instead, since the paper may number a different isoform.",
    "The sequence and description come from UniProt (CC BY 4.0), not from ChEMBL.",
    "The description is UniProt's own, shortened to its first sentences; m shows all of it.",
    "",
    "# Flags",
    ">n   records giving only a bound, such as > 10000 (never averaged)",
    "∅n   records without a value (counted, never estimated)",
    "?n   records whose relation is missing or approximate, ~ (left out of the median)",
    "!n   records with a ChEMBL data-validity warning (left out unless you include them)",
    "×n   potential duplicates (left out unless you include them)",
    "&n   records measured on another form of the compound, such as a salt",
    "¬n   records ChEMBL reports as inactive at the concentration tested (a result, not a gap)",
    "½    fewer than half of the row's records gave a measurable number, the rest being bounds",
    "     or inactives, so the median is biased towards potency: read it with the > and ¬ counts",
    "↔    the values span more than 100-fold, or an IQR of more than ten-fold, which usually",
    "     means pooled assay formats or conditions: too wide for a median to stand for them",
    "↑    a reciprocal unit such as M-1, usually an association constant: a larger value means",
    "     tighter binding, the opposite of the other rows",
];

fn draw_help(frame: &mut Frame, area: Rect, explorer: &mut Explorer) {
    let popup = area.centered(
        Constraint::Length(area.width.saturating_sub(4).min(92)),
        Constraint::Length(area.height.saturating_sub(2)),
    );
    let block = Block::bordered()
        .title(" Help ")
        .title_bottom(" ↑↓ scroll · Esc close ");
    let inner = block.inner(popup);

    let mut text: Vec<String> = HELP.iter().map(|line| line.to_string()).collect();
    text.push(String::new());
    text.push("# About this data".to_string());
    if explorer.loaded.warnings.is_empty() {
        text.push("No warnings about how these records were loaded.".to_string());
    }
    text.extend(explorer.loaded.warnings.iter().map(|w| format!("! {w}")));
    text.push(format!(
        "Data from ChEMBL ({}), {LICENSE_NAME}, {LICENSE_URL}",
        explorer
            .loaded
            .provenance
            .chembl_release
            .as_deref()
            .unwrap_or("release not reported")
    ));
    text.push("Please cite:".to_string());
    for citation in [CITATION_PRIMARY, CITATION_DATABASE, CITATION_WEB_SERVICES] {
        text.push(format!("- {citation}"));
    }

    // Wrapped here rather than by the widget, so the end is known and
    // scrolling can stop there.
    let lines: Vec<Line> = text
        .iter()
        .flat_map(|line| match line.strip_prefix("# ") {
            Some(heading) => vec![Line::from(heading.to_string()).bold()],
            None => wrap_text(line, usize::from(inner.width))
                .into_iter()
                .map(Line::from)
                .collect(),
        })
        .collect();

    let page = usize::from(inner.height).max(1);
    explorer.page = page;
    explorer.help_scroll = explorer.help_scroll.min(lines.len().saturating_sub(page));
    let shown: Vec<Line> = lines
        .into_iter()
        .skip(explorer.help_scroll)
        .take(page)
        .collect();

    frame.render_widget(Clear, popup);
    frame.render_widget(Paragraph::new(shown).block(block), popup);
}

// ---------------------------------------------------------------- text

fn right(text: &str) -> Cell<'static> {
    Cell::from(Text::from(text.to_string()).right_aligned())
}

/// Width of a column: its widest cell or its title, up to `cap`.
fn widest(
    cells: &[GroupCells],
    title: &str,
    cap: usize,
    of: impl Fn(&GroupCells) -> &String,
) -> usize {
    cells
        .iter()
        .map(|c| of(c).chars().count())
        .max()
        .unwrap_or(0)
        .min(cap)
        .max(title.chars().count())
}

fn key_lines(keys: &[&str], width: usize) -> Vec<Line<'static>> {
    let keys: Vec<String> = keys.iter().map(|key| key.to_string()).collect();
    wrap_parts(&keys, " · ", width)
        .into_iter()
        .map(|line| Line::from(line).dim())
        .collect()
}

/// Join parts into as few lines as fit, breaking only between parts.
fn wrap_parts(parts: &[String], separator: &str, width: usize) -> Vec<String> {
    let mut lines: Vec<String> = Vec::new();
    for part in parts {
        match lines.last_mut() {
            Some(line)
                if line.chars().count() + separator.chars().count() + part.chars().count()
                    <= width =>
            {
                line.push_str(separator);
                line.push_str(part);
            }
            _ => lines.push(part.clone()),
        }
    }
    lines
}

/// Wrap at spaces. Lines that already fit keep their own spacing.
fn wrap_text(text: &str, width: usize) -> Vec<String> {
    if text.chars().count() <= width {
        return vec![text.to_string()];
    }
    let words: Vec<String> = text.split_whitespace().map(str::to_string).collect();
    wrap_parts(&words, " ", width)
}
