//! The interactive explorer, driven by keys and drawn to an in-memory
//! terminal, over records captured from ChEMBL.

#[path = "../crates/chembl_api/tests/support/mod.rs"]
mod support;

use std::time::Duration;

use chembl_api::{AssayType, ChemblClient, ClientConfig, TargetRef};
use chembl_terminal::analysis::{ActivityGroup, CensoredPolicy, Filters};
use chembl_terminal::app::{
    DataSource, Loaded, ProteinInfo, RunOptions, TargetProteinInfo, load_compound,
    variants_for_target,
};
use chembl_terminal::protein::place;
use chembl_terminal::ui::tui::state::{Explorer, FilterItem, Screen, Sort};
use chembl_terminal::ui::tui::view::{MIN_HEIGHT, MIN_WIDTH, draw, draw_loading};
use chembl_terminal::uniprot::{ProteinEntry, UniprotClient, UniprotConfig};
use chembl_terminal::util::{format_value, now_unix};
use ratatui::Terminal;
use ratatui::backend::TestBackend;
use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};
use ratatui::style::Modifier;
use support::TestServer;

fn loaded() -> Loaded {
    let server = TestServer::start_with_fixtures();
    let mut client = ChemblClient::new(ClientConfig {
        base_url: server.base_url(),
        min_request_interval: Duration::from_millis(1),
        ..ClientConfig::new("chembl_terminal-tests")
    })
    .expect("client");
    load_compound(
        "imatinib",
        &RunOptions::default(),
        Some(&mut client),
        None,
        |_| {},
    )
    .expect("loaded")
}

fn explorer() -> Explorer {
    Explorer::new(loaded(), Filters::default())
}

fn press(explorer: &mut Explorer, code: KeyCode) {
    explorer.handle_key(KeyEvent::new(code, KeyModifiers::NONE));
}

fn type_keys(explorer: &mut Explorer, keys: &str) {
    for c in keys.chars() {
        press(explorer, KeyCode::Char(c));
    }
}

fn human_target(id: &str, name: &str) -> TargetRef {
    let mut target = TargetRef::new(id);
    target.pref_name = Some(name.to_string());
    target.organism = Some("Homo sapiens".to_string());
    target
}

/// The protein data `p` would fetch for ABL1, built from the saved UniProt
/// response rather than invented: the sequence is the real one, so every
/// mutation has to land on its own residue.
fn abl1_protein(explorer: &Explorer) -> ProteinInfo {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/uniprot_P00519_P11274.json");
    let body = std::fs::read_to_string(&path).expect("UniProt fixture");
    let server = TestServer::start(move |_target, _count| support::Reply::json(body.clone()));
    let mut client = UniprotClient::new(UniprotConfig {
        base_url: server.base_url(),
        min_request_interval: Duration::from_millis(1),
        ..UniprotConfig::new("chembl_terminal test")
    })
    .expect("client");
    let entry: ProteinEntry = client
        .proteins(&["P00519".to_string()])
        .expect("entries")
        .into_iter()
        .find(|entry| entry.accession == "P00519")
        .expect("P00519");

    let variants: Vec<String> = variants_for_target(&explorer.loaded.records, "CHEMBL1862")
        .into_iter()
        .map(|(mutation, _)| mutation)
        .collect();
    assert!(
        variants.iter().any(|v| v == "T315I"),
        "the records must contain T315I: {variants:?}"
    );

    ProteinInfo {
        target: human_target("CHEMBL1862", "Tyrosine-protein kinase ABL1"),
        target_type: Some("SINGLE PROTEIN".to_string()),
        proteins: vec![TargetProteinInfo {
            mutations: place(&variants, &entry.sequence),
            entry,
            chembl_description: Some("Tyrosine-protein kinase ABL1".to_string()),
            relationship: Some("SINGLE PROTEIN".to_string()),
        }],
        unknown_accessions: Vec::new(),
        unattributed: Vec::new(),
        warnings: Vec::new(),
        source: DataSource::Network,
        fetched_at: now_unix(),
    }
}

/// Select the ABL1 row for `variant`, whatever the measurement type.
fn select_abl1_variant(explorer: &mut Explorer, variant: Option<&str>) {
    let at = explorer
        .rows
        .iter()
        .position(|&i| {
            let key = &explorer.analysis.groups[i].key;
            key.target.chembl_id == "CHEMBL1862" && key.variant.as_deref() == variant
        })
        .unwrap_or_else(|| panic!("an ABL1 row for {variant:?}"));
    explorer.table.select(Some(at));
}

/// The characters drawn with a modifier, in screen order. On the protein
/// screen these are the marked residues: nothing else there is styled.
fn marked_chars(explorer: &mut Explorer, width: u16, height: u16, modifier: Modifier) -> String {
    let mut terminal = Terminal::new(TestBackend::new(width, height)).expect("terminal");
    terminal.draw(|frame| draw(frame, explorer)).expect("draw");
    terminal
        .backend()
        .buffer()
        .content
        .iter()
        .filter(|cell| cell.modifier.contains(modifier))
        .map(|cell| cell.symbol())
        .collect()
}

fn screen(explorer: &mut Explorer, width: u16, height: u16) -> String {
    let mut terminal = Terminal::new(TestBackend::new(width, height)).expect("terminal");
    terminal.draw(|frame| draw(frame, explorer)).expect("draw");
    terminal.backend().to_string()
}

/// The group checked by hand in `fixtures_analysis.rs`.
fn select_abl1_ic50(explorer: &mut Explorer) {
    let at = explorer
        .rows
        .iter()
        .position(|&i| {
            let key = &explorer.analysis.groups[i].key;
            key.target.chembl_id == "CHEMBL1862"
                && key.standard_type == "IC50"
                && key.variant.is_none()
        })
        .expect("ABL1 IC50 row");
    explorer.table.select(Some(at));
}

/// Move the filter menu to `item` and press space.
fn toggle(explorer: &mut Explorer, item: &FilterItem) {
    let at = explorer
        .items
        .iter()
        .position(|(candidate, _)| candidate == item)
        .unwrap_or_else(|| panic!("{item:?} is not offered"));
    if explorer.screen != Screen::Filters {
        press(explorer, KeyCode::Char('f'));
    }
    press(explorer, KeyCode::Char('g'));
    for _ in 0..at {
        press(explorer, KeyCode::Down);
    }
    press(explorer, KeyCode::Char(' '));
}

#[test]
fn every_filter_in_force_is_on_the_results_screen() {
    let mut explorer = explorer();
    for (width, height) in [(80, 24), (160, 40)] {
        let text = screen(&mut explorer, width, height);
        for expected in [
            "IMATINIB",
            "CHEMBL941",
            "ChEMBL_37",
            "Type: Ki Kd IC50 EC50",
            "Assay: all",
            "Organism: all",
            "Bounds: flagged, not averaged",
            "ChEMBL warnings: not in medians",
            "Duplicates: not in medians",
            "Sort: N, largest first (a target's rows together)",
            "300 records",
        ] {
            assert!(
                text.contains(expected),
                "`{expected}` missing at {width} columns:\n{text}"
            );
        }
    }
}

#[test]
fn a_median_always_has_its_sample_size_and_spread_beside_it() {
    let mut explorer = explorer();
    select_abl1_ic50(&mut explorer);
    for width in [MIN_WIDTH, 80, 100, 160] {
        let text = screen(&mut explorer, width, 30);
        let header = text
            .lines()
            .find(|line| line.contains("MEDIAN"))
            .expect("header");
        assert!(
            header.contains(" N ") && header.contains("IQR"),
            "at {width} columns:\n{text}"
        );
        // The hand-checked ABL1 group: six values, median 104, 38 to 1100.
        assert!(
            text.contains("IC50 median 104 nM from 6 values"),
            "at {width} columns:\n{text}"
        );
        assert!(text.contains("range 38.0–1100"), "{text}");
        assert!(text.contains("7 records · log scale"), "{text}");
        assert!(text.contains("1 potential duplicate (excluded)"), "{text}");
    }
}

#[test]
fn numbers_are_never_cut_short_to_fit() {
    let mut explorer = explorer();
    for width in [MIN_WIDTH, 80, 136, 160] {
        for at in 0..explorer.rows.len() {
            explorer.table.select(Some(at));
            let Some(summary) = explorer.selected_group().and_then(|g| g.summary.clone()) else {
                continue;
            };
            let text = screen(&mut explorer, width, 24);
            let row = text.lines().find(|l| l.contains('▶')).expect("selection");
            let words: Vec<&str> = row.split_whitespace().collect();
            assert!(words.contains(&summary.n.to_string().as_str()), "{row}");
            assert!(
                words.contains(&format_value(summary.median).as_str()),
                "at {width} columns: {row}"
            );
            if summary.has_spread() {
                let iqr = format!("{}–{}", format_value(summary.q1), format_value(summary.q3));
                assert!(words.contains(&iqr.as_str()), "at {width} columns: {row}");
            }
        }
    }
}

#[test]
fn mutant_rows_can_be_told_apart_at_every_width() {
    let mut explorer = explorer();
    type_keys(&mut explorer, "/CHEMBL1862");
    press(&mut explorer, KeyCode::Enter);
    let names = ["T315I", "E255K", "H396P", "M351T", "Q252H", "Y253F"];
    for width in [MIN_WIDTH, 80, 160] {
        let text = screen(&mut explorer, width, 40);
        for name in names {
            assert!(
                text.contains(&format!("({name})")),
                "{name} missing at {width} columns:\n{text}"
            );
        }
    }

    type_keys(&mut explorer, "/");
    press(&mut explorer, KeyCode::Esc);
    let at = explorer
        .rows
        .iter()
        .position(|&i| explorer.analysis.groups[i].key.is_unspecified_mutant())
        .expect("a mutant ChEMBL does not name");
    explorer.table.select(Some(at));
    let text = screen(&mut explorer, 100, 30);
    assert!(text.contains("(mutant?)"), "{text}");
    assert!(text.contains("does not say which mutant"), "{text}");
}

#[test]
fn a_single_value_is_not_given_a_spread() {
    let mut explorer = explorer();
    let at = explorer
        .rows
        .iter()
        .position(|&i| {
            explorer.analysis.groups[i]
                .summary
                .as_ref()
                .is_some_and(|s| s.n == 1)
        })
        .expect("a group of one");
    explorer.table.select(Some(at));
    let text = screen(&mut explorer, 100, 30);
    assert!(
        text.contains("a single value, so there is no spread"),
        "{text}"
    );
}

#[test]
fn search_narrows_the_rows_and_says_so() {
    let mut explorer = explorer();
    let all = explorer.rows.len();

    // `q` and `f` are text here, not commands.
    type_keys(&mut explorer, "/qf");
    assert!(!explorer.quit);
    assert_eq!(explorer.search, "qf");
    press(&mut explorer, KeyCode::Esc);
    assert_eq!(explorer.rows.len(), all);

    type_keys(&mut explorer, "/chembl1862");
    press(&mut explorer, KeyCode::Enter);
    assert_eq!(explorer.screen, Screen::Results);
    assert!(!explorer.rows.is_empty() && explorer.rows.len() < all);
    for &i in &explorer.rows {
        assert_eq!(
            explorer.analysis.groups[i].key.target.chembl_id,
            "CHEMBL1862"
        );
    }
    let hidden = all - explorer.rows.len();
    let text = screen(&mut explorer, 100, 30);
    assert!(
        text.contains(&format!(
            "Search: \"chembl1862\" hides {hidden} of {all} rows"
        )),
        "{text}"
    );

    press(&mut explorer, KeyCode::Esc);
    assert_eq!(explorer.rows.len(), all, "Esc clears the search");
}

#[test]
fn a_search_without_matches_explains_the_empty_table() {
    let mut explorer = explorer();
    type_keys(&mut explorer, "/zzzz");
    press(&mut explorer, KeyCode::Enter);
    assert!(explorer.selected_group().is_none());
    // Keys on an empty table must be harmless.
    for code in [KeyCode::Down, KeyCode::PageDown, KeyCode::Enter] {
        press(&mut explorer, code);
    }
    assert_eq!(explorer.screen, Screen::Results);
    let text = screen(&mut explorer, 80, 24);
    assert!(text.contains("Press r to reset"), "{text}");
}

#[test]
fn filters_apply_at_once_and_reset() {
    let mut explorer = explorer();
    let kept = explorer.analysis.counts.kept;
    let medians = |explorer: &Explorer| -> Vec<(String, f64)> {
        let mut all: Vec<(String, f64)> = explorer
            .analysis
            .groups
            .iter()
            .filter_map(|g| Some((format!("{:?}", g.key), g.summary.as_ref()?.median)))
            .collect();
        all.sort_by(|a, b| a.0.cmp(&b.0));
        all
    };
    let before = medians(&explorer);

    toggle(&mut explorer, &FilterItem::Censored(CensoredPolicy::Drop));
    assert!(explorer.analysis.counts.excluded_censored > 0);
    assert_eq!(
        before,
        medians(&explorer),
        "bounds were never in the medians, so dropping them changes none"
    );

    let human = FilterItem::Organism(Some("Homo sapiens".to_string()));
    toggle(&mut explorer, &human);
    assert!(explorer.is_on(&human));
    assert!(
        explorer
            .analysis
            .groups
            .iter()
            .all(|g| g.key.target.organism.as_deref() == Some("Homo sapiens"))
    );
    press(&mut explorer, KeyCode::Esc);
    let text = screen(&mut explorer, 120, 30);
    assert!(text.contains("Organism: Homo sapiens"), "{text}");
    assert!(text.contains("Bounds: dropped"), "{text}");
    assert!(
        text.contains(&format!(
            "{} removed by filters",
            300 - explorer.analysis.counts.kept
        )),
        "{text}"
    );

    press(&mut explorer, KeyCode::Char('r'));
    assert_eq!(explorer.analysis.counts.kept, kept);
    assert_eq!(before, medians(&explorer));
}

#[test]
fn the_last_measurement_type_cannot_be_switched_off() {
    // An empty list means "all types" to the filters, so switching off the
    // last one would silently show everything.
    let mut explorer = explorer();
    for name in ["Ki", "Kd", "IC50"] {
        toggle(&mut explorer, &FilterItem::ActivityType(name.to_string()));
    }
    assert_eq!(explorer.filters.activity_types, ["EC50"]);
    toggle(&mut explorer, &FilterItem::ActivityType("EC50".to_string()));
    assert_eq!(explorer.filters.activity_types, ["EC50"]);
    let text = screen(&mut explorer, 80, 40);
    assert!(
        text.contains("At least one measurement type has to stay on."),
        "{text}"
    );

    toggle(&mut explorer, &FilterItem::ActivityType("Ki".to_string()));
    assert_eq!(
        explorer.filters.activity_types,
        ["Ki", "EC50"],
        "the display order does not depend on the order of toggling"
    );
}

#[test]
fn a_missing_assay_type_and_a_reciprocal_unit_are_explained() {
    let mut loaded = loaded();
    loaded.records.truncate(1);
    let record = &mut loaded.records[0];
    record.assay_type = AssayType::Other(String::new());
    record.standard_type = "Ki".to_string();
    record.units = Some("M-1".to_string());
    let mut explorer = Explorer::new(loaded, Filters::default());

    for width in [80, 100, 160] {
        let text = screen(&mut explorer, width, 30);
        let row = text.lines().find(|line| line.contains('▶')).expect("a row");
        assert!(row.contains(" —  ") && row.contains("M-1"), "{text}");
        assert!(row.contains('↑'), "{text}");
        // The end of this line may be cut off at 80 columns.
        assert!(text.contains("assay type not rec"), "{text}");
        assert!(
            text.contains("larger usually means tighter binding"),
            "{text}"
        );
    }
    // The filter list names it too, rather than showing an empty line.
    press(&mut explorer, KeyCode::Char('f'));
    let text = screen(&mut explorer, 100, 40);
    assert!(text.contains("type not recorded"), "{text}");
}

#[test]
fn assay_types_switch_off_one_by_one_but_never_all() {
    let mut explorer = explorer();
    let kinds: Vec<FilterItem> = explorer
        .items
        .iter()
        .map(|(item, _)| item.clone())
        .filter(|item| matches!(item, FilterItem::AssayType(_)))
        .collect();
    assert!(kinds.len() > 1, "{kinds:?}");
    for kind in &kinds {
        toggle(&mut explorer, kind);
    }
    let on: Vec<_> = kinds.iter().filter(|k| explorer.is_on(k)).collect();
    assert_eq!(on, [&kinds[kinds.len() - 1]], "the last one stays on");
    assert!(explorer.message.is_some());

    for kind in &kinds[..kinds.len() - 1] {
        toggle(&mut explorer, kind);
    }
    assert!(
        explorer.filters.assay_types.is_empty(),
        "everything on is the same as no filter"
    );
}

#[test]
fn sorting_by_median_never_ranks_across_types_or_units() {
    let mut explorer = explorer();
    type_keys(&mut explorer, "ss");
    assert_eq!(explorer.sort, Sort::Median);

    let groups: Vec<_> = explorer
        .rows
        .iter()
        .map(|&i| &explorer.analysis.groups[i])
        .collect();
    // Sections come first whatever the sort, so each is checked on its own.
    let mut sections = Vec::new();
    let mut finished = Vec::new();
    for pair in groups.windows(2) {
        let block = |i: usize| (&pair[i].key.standard_type, &pair[i].key.units);
        if pair[0].section != pair[1].section {
            sections.push(pair[0].section);
            assert!(
                !sections.contains(&pair[1].section),
                "{:?} appears in two separate places",
                pair[1].section
            );
            finished.clear();
            continue;
        }
        if block(0) != block(1) {
            finished.push(block(0));
            assert!(
                !finished.contains(&block(1)),
                "{:?} appears in two separate places",
                block(1)
            );
        } else if let (Some(a), Some(b)) = (&pair[0].summary, &pair[1].summary) {
            assert!(a.median <= b.median);
        } else {
            assert!(pair[1].summary.is_none(), "groups without a median go last");
        }
    }
    let text = screen(&mut explorer, 100, 30);
    assert!(text.contains("within each type and unit"), "{text}");
}

#[test]
fn changing_the_sort_keeps_the_same_row_selected() {
    let mut explorer = explorer();
    for _ in 0..5 {
        press(&mut explorer, KeyCode::Down);
    }
    let key = explorer.selected_group().expect("a row").key.clone();
    press(&mut explorer, KeyCode::Char('s'));
    assert_eq!(explorer.selected_group().expect("a row").key, key);
}

#[test]
fn details_mark_exactly_the_records_that_are_in_the_median() {
    let mut explorer = explorer();
    for at in 0..explorer.rows.len() {
        explorer.table.select(Some(at));
        let group = explorer.selected_group().expect("group").clone();
        let rows = explorer.detail_rows();
        assert_eq!(rows.len(), group.n_records);
        let counted = rows.iter().filter(|row| row.excluded.is_none()).count();
        assert_eq!(counted, group.summary.as_ref().map_or(0, |s| s.n));
    }

    select_abl1_ic50(&mut explorer);
    press(&mut explorer, KeyCode::Enter);
    assert_eq!(explorer.screen, Screen::Details);
    let text = screen(&mut explorer, 100, 30);
    assert!(
        text.contains("7 records · ✓ 6 counted in the median · – 1 left out"),
        "{text}"
    );
    press(&mut explorer, KeyCode::Esc);
    assert_eq!(explorer.screen, Screen::Results);

    // ABL1 T315I has one IC50, and it is only a bound.
    type_keys(&mut explorer, "/t315i");
    press(&mut explorer, KeyCode::Enter);
    while explorer.selected_group().expect("a row").key.standard_type != "IC50" {
        press(&mut explorer, KeyCode::Down);
    }
    press(&mut explorer, KeyCode::Enter);
    let text = screen(&mut explorer, 100, 30);
    assert!(text.contains("ABL1 (T315I)"), "{text}");
    assert!(
        text.contains("✓ 0 counted in the median · – 1 left out"),
        "{text}"
    );
    assert!(
        text.contains("Left out of the median: a bound, not an exact value"),
        "{text}"
    );
}

#[test]
fn duplicates_can_be_let_into_the_medians() {
    let mut explorer = explorer();
    let median = |explorer: &mut Explorer| {
        select_abl1_ic50(explorer);
        let summary = explorer.selected_group().and_then(|g| g.summary.clone());
        summary.map(|s| (s.n, s.median.round()))
    };
    assert_eq!(median(&mut explorer), Some((6, 104.0)));
    assert!(!explorer.is_on(&FilterItem::Duplicates));
    toggle(&mut explorer, &FilterItem::Duplicates);
    assert_eq!(median(&mut explorer), Some((7, 98.0)));
    press(&mut explorer, KeyCode::Esc);
    let text = screen(&mut explorer, 120, 30);
    assert!(text.contains("Duplicates: in medians"), "{text}");
}

#[test]
fn a_row_of_only_duplicates_says_why_it_has_no_median() {
    let mut loaded = loaded();
    for record in &mut loaded.records {
        record.potential_duplicate = true;
    }
    let mut explorer = Explorer::new(loaded, Filters::default());
    select_abl1_ic50(&mut explorer);
    let text = screen(&mut explorer, MIN_WIDTH, MIN_HEIGHT);
    assert!(
        text.contains("every exact value is a potential duplicate"),
        "{text}"
    );
}

#[test]
fn records_of_another_form_are_counted_in_the_row() {
    let mut loaded = loaded();
    for record in &mut loaded.records {
        record.molecule_chembl_id = "CHEMBL1642".to_string();
    }
    let mut explorer = Explorer::new(loaded, Filters::default());
    select_abl1_ic50(&mut explorer);
    let text = screen(&mut explorer, 160, 40);
    let row = text.lines().find(|l| l.contains('▶')).expect("selection");
    assert!(row.contains("&7"), "{row}");
    assert!(text.contains("7 on another form"), "{text}");
}

#[test]
fn details_name_the_form_that_was_tested() {
    let mut loaded = loaded();
    for record in &mut loaded.records {
        record.molecule_chembl_id = "CHEMBL1642".to_string();
    }
    let mut explorer = Explorer::new(loaded, Filters::default());
    select_abl1_ic50(&mut explorer);
    press(&mut explorer, KeyCode::Enter);
    let text = screen(&mut explorer, MIN_WIDTH, MIN_HEIGHT);
    assert!(text.contains("tested as CHEMBL1642"), "{text}");

    for record in &mut explorer.loaded.records {
        record.molecule_chembl_id.clear();
    }
    let text = screen(&mut explorer, MIN_WIDTH, MIN_HEIGHT);
    assert!(text.contains("tested form not recorded"), "{text}");
}

#[test]
fn help_opens_over_any_screen_and_scrolls_to_the_citations() {
    let mut explorer = explorer();
    press(&mut explorer, KeyCode::Enter);
    press(&mut explorer, KeyCode::Char('?'));
    let text = screen(&mut explorer, 80, 24);
    assert!(text.contains("Keys"), "{text}");
    press(&mut explorer, KeyCode::Char('G'));
    let text = screen(&mut explorer, 80, 24);
    assert!(text.contains("10.1093/nar/gkv352"), "{text}");
    press(&mut explorer, KeyCode::Up);
    press(&mut explorer, KeyCode::Esc);
    assert_eq!(explorer.screen, Screen::Details, "back to where it opened");
}

#[test]
fn pressing_p_asks_for_the_protein_behind_the_selected_row() {
    let mut explorer = explorer();
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Char('p'));
    assert_eq!(explorer.screen, Screen::Protein);
    assert!(explorer.protein_is_loading());

    let text = screen(&mut explorer, 80, 24);
    assert!(text.contains("Looking up the protein"), "{text}");

    let request = explorer.take_protein_request().expect("a request");
    assert_eq!(request.target_chembl_id, "CHEMBL1862");
    assert!(
        request
            .variants
            .contains(&("T315I".to_string(), Some("P00519".to_string()))),
        "the mutation and its accession come from the records: {:?}",
        request.variants
    );
    assert!(
        explorer.take_protein_request().is_none(),
        "one request per press"
    );

    // Asking again for a target already fetched needs no second request.
    let info = abl1_protein(&explorer);
    explorer.put_protein("CHEMBL1862", info);
    press(&mut explorer, KeyCode::Esc);
    press(&mut explorer, KeyCode::Char('p'));
    assert!(!explorer.protein_is_loading());
    assert!(explorer.take_protein_request().is_none());
}

#[test]
fn the_protein_screen_describes_the_protein_and_marks_its_mutations() {
    let mut explorer = explorer();
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Char('p'));
    let info = abl1_protein(&explorer);
    explorer.put_protein("CHEMBL1862", info);

    let text = screen(&mut explorer, 100, 44);
    for expected in [
        "Tyrosine-protein kinase ABL1",
        "CHEMBL1862",
        "ABL1",
        "UniProt P00519",
        "reviewed (Swiss-Prot)",
        "1130 residues",
        // UniProt's own description, which ChEMBL does not serve.
        "What it does: Non-receptor tyrosine-protein kinase",
        "T315I (315)",
        "This row's mutant — T315I: threonine (T) 315 replaced by isoleucine (I)",
        // The sequence itself, numbered from 1.
        "MLEICLKLVG",
        // The sequence is the reference one; the mutant's own is not shown.
        "not the mutant's own",
        "CC BY 4.0",
    ] {
        assert!(text.contains(expected), "`{expected}` missing:\n{text}");
    }

    // Both residues ChEMBL records at 315 are listed, since T315I and T315N
    // are different mutants of the same position. (The list wraps, so only
    // the label is matched here.)
    assert!(text.contains("T315N"), "{text}");

    // UniProt's description runs to paragraphs; the screen opens with its
    // first sentences and says where the rest is.
    assert!(
        text.contains("Press m for UniProt's full description"),
        "{text}"
    );
    press(&mut explorer, KeyCode::Char('m'));
    let whole = screen(&mut explorer, 100, 44);
    assert!(
        whole.contains("Phosphorylation of WASF3 is critical"),
        "m shows the rest of what UniProt wrote:\n{whole}"
    );
    assert!(
        !whole.contains("PubMed:22810897"),
        "UniProt's inline citations are dropped from the prose:\n{whole}"
    );
}

#[test]
fn a_mutant_chembl_cannot_name_is_listed_rather_than_marked() {
    let mut explorer = explorer();
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Char('p'));
    let mut info = abl1_protein(&explorer);
    let sequence = info.proteins[0].entry.sequence.clone();
    info.proteins[0].mutations = place(
        &[
            "T315I".to_string(),
            "UNDEFINED MUTATION".to_string(),
            "deletion of exon 4".to_string(),
        ],
        &sequence,
    );
    explorer.put_protein("CHEMBL1862", info);

    let text = screen(&mut explorer, 100, 44);
    assert!(
        text.contains("ChEMBL does not say which residue changed"),
        "{text}"
    );
    assert!(
        text.contains("not written as a single substitution"),
        "{text}"
    );
    let marked = marked_chars(&mut explorer, 100, 80, Modifier::REVERSED);
    assert_eq!(
        marked, "T",
        "only the one mutation with a position is marked"
    );
}

#[test]
fn the_marked_residue_is_the_one_the_sequence_holds() {
    let mut explorer = explorer();
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Char('p'));
    let info = abl1_protein(&explorer);
    let placed = info.proteins[0].mutations.positions();
    assert!(placed.contains(&315));
    explorer.put_protein("CHEMBL1862", info);

    // Tall enough for the whole sequence, then read back what was marked.
    let here = marked_chars(&mut explorer, 100, 80, Modifier::REVERSED);
    assert_eq!(here, "T", "only threonine 315 is this row's own mutation");

    let others = marked_chars(&mut explorer, 100, 80, Modifier::UNDERLINED);
    assert_eq!(
        others.chars().count(),
        placed.len() - 1,
        "every other mutated residue in these records is marked: {others}"
    );
    assert!(
        others.chars().all(|c| c.is_ascii_uppercase()),
        "only residues are marked: {others}"
    );
}

#[test]
fn a_row_with_no_mutant_still_shows_the_protein() {
    let mut explorer = explorer();
    select_abl1_variant(&mut explorer, None);
    press(&mut explorer, KeyCode::Char('p'));
    let info = abl1_protein(&explorer);
    explorer.put_protein("CHEMBL1862", info);
    let text = screen(&mut explorer, 100, 44);
    assert!(text.contains("UniProt P00519"), "{text}");
    assert!(
        !text.contains("This row's mutant"),
        "this row is not a mutant:\n{text}"
    );
    assert!(text.contains("Mutated residues marked below"), "{text}");
    let here = marked_chars(&mut explorer, 100, 80, Modifier::REVERSED);
    assert!(
        here.is_empty(),
        "nothing is this row's own mutation: {here}"
    );
}

#[test]
fn a_target_with_no_protein_says_so() {
    let mut explorer = explorer();
    press(&mut explorer, KeyCode::Char('p'));
    let target = explorer
        .protein_target
        .clone()
        .expect("a target was asked for");
    explorer.take_protein_request();
    explorer.put_protein(
        &target,
        ProteinInfo {
            target: human_target(&target, "K562"),
            target_type: Some("CELL-LINE".to_string()),
            proteins: Vec::new(),
            unknown_accessions: Vec::new(),
            unattributed: Vec::new(),
            warnings: Vec::new(),
            source: DataSource::Cache,
            fetched_at: now_unix(),
        },
    );
    let text = screen(&mut explorer, 90, 30);
    assert!(text.contains("to show. Target type"), "{text}");
    assert!(text.contains("ChEMBL records no protein"), "{text}");
    assert!(text.contains("CELL-LINE"), "{text}");
    assert!(
        !text.contains("UniProt"),
        "nothing here came from UniProt, so it is not credited:\n{text}"
    );
}

#[test]
fn a_protein_that_could_not_be_saved_is_shown_with_a_warning() {
    let mut explorer = explorer();
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Char('p'));
    let mut info = abl1_protein(&explorer);
    info.warnings = vec!["P00519 could not be saved to the cache (disk is full).".to_string()];
    explorer.put_protein("CHEMBL1862", info);
    let text = screen(&mut explorer, 100, 44);
    assert!(text.contains("! P00519 could not be saved"), "{text}");
    assert!(text.contains("UniProt P00519"), "{text}");
}

#[test]
fn protein_messages_have_no_runs_of_spaces() {
    let mut explorer = explorer();
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Char('p'));
    let mut info = abl1_protein(&explorer);
    info.proteins.clear();
    info.unknown_accessions = vec!["P99999".to_string()];
    info.unattributed = vec!["T315I".to_string()];
    explorer.put_protein("CHEMBL1862", info);
    let text = screen(&mut explorer, 250, 30);
    for expected in [
        "no sequence to show. Target type: ",
        "names for this target, so its sequence is not shown.",
        "does not say which protein was mutated: T315I.",
    ] {
        assert!(text.contains(expected), "`{expected}` missing:\n{text}");
    }
}

#[test]
fn asking_for_a_protein_without_a_row_says_so_on_the_results_screen() {
    let mut explorer = explorer();
    type_keys(&mut explorer, "/nothing matches this");
    press(&mut explorer, KeyCode::Enter);
    press(&mut explorer, KeyCode::Char('p'));
    assert_eq!(explorer.screen, Screen::Results);
    for (width, height) in [(120, 40), (MIN_WIDTH, MIN_HEIGHT)] {
        let text = screen(&mut explorer, width, height);
        assert!(text.contains("Select a row first."), "{text}");
    }
    press(&mut explorer, KeyCode::Down);
    let text = screen(&mut explorer, 120, 40);
    assert!(!text.contains("Select a row first."), "{text}");
}

#[test]
fn each_protein_keeps_its_own_loading_and_error_state() {
    let mut explorer = explorer();
    let info = abl1_protein(&explorer);
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Char('p'));
    explorer.take_protein_request().expect("ABL1 is asked for");
    explorer.put_protein("CHEMBL1862", info);
    press(&mut explorer, KeyCode::Esc);

    // Another target starts loading, and ABL1 is opened meanwhile.
    let other = (0..explorer.rows.len())
        .find(|&row| {
            let group = &explorer.analysis.groups[explorer.rows[row]];
            group.key.target.chembl_id != "CHEMBL1862"
        })
        .expect("another target");
    explorer.table.select(Some(other));
    press(&mut explorer, KeyCode::Char('p'));
    let slow = explorer
        .take_protein_request()
        .expect("a request")
        .target_chembl_id;
    press(&mut explorer, KeyCode::Esc);
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Char('p'));
    let text = screen(&mut explorer, 100, 44);
    assert!(text.contains("UniProt P00519"), "{text}");
    assert!(!text.contains("Looking up"), "{text}");

    // Its failure does not touch ABL1 either.
    explorer.protein_failed(&slow, "no answer");
    let text = screen(&mut explorer, 100, 44);
    assert!(text.contains("UniProt P00519"), "{text}");
    assert!(!text.contains("no answer"), "{text}");

    press(&mut explorer, KeyCode::Esc);
    explorer.table.select(Some(other));
    press(&mut explorer, KeyCode::Char('p'));
    assert!(explorer.protein_is_loading(), "opening it again retries");
    explorer.take_protein_request().expect("a second try");
    press(&mut explorer, KeyCode::Esc);
    press(&mut explorer, KeyCode::Char('p'));
    assert!(explorer.protein_is_loading());
    assert!(
        explorer.take_protein_request().is_none(),
        "one that is on its way is not asked for twice"
    );
}

#[test]
fn control_characters_from_the_data_are_not_drawn() {
    let evil = "a\u{1b}[2J\u{9b}2J\u{7}\r\nb";
    let mut loaded = loaded();
    loaded.compound.pref_name = Some(evil.to_string());
    loaded.warnings = vec![evil.to_string()];
    for record in &mut loaded.records {
        record.target.pref_name = Some(evil.to_string());
        record.target.organism = Some(evil.to_string());
        record.units = Some(evil.to_string());
        record.assay_chembl_id = Some(evil.to_string());
    }
    let mut explorer = Explorer::new(loaded, Filters::default());
    let mut info = abl1_protein(&explorer);
    info.target.pref_name = Some(evil.to_string());
    info.proteins[0].entry.function = Some(evil.to_string());
    info.proteins[0].entry.name = Some(evil.to_string());
    let check = |explorer: &mut Explorer| {
        let mut terminal = Terminal::new(TestBackend::new(120, 40)).expect("terminal");
        terminal.draw(|frame| draw(frame, explorer)).expect("draw");
        for cell in terminal.backend().buffer().content() {
            assert!(!cell.symbol().contains(char::is_control), "{cell:?}");
        }
    };
    check(&mut explorer);
    press(&mut explorer, KeyCode::Enter);
    check(&mut explorer);
    press(&mut explorer, KeyCode::Esc);
    press(&mut explorer, KeyCode::Char('f'));
    check(&mut explorer);
    press(&mut explorer, KeyCode::Esc);
    press(&mut explorer, KeyCode::Char('p'));
    let target = explorer.protein_target.clone().expect("a target");
    explorer.put_protein(&target, info);
    check(&mut explorer);
}

#[test]
fn a_failed_protein_lookup_is_explained_and_recoverable() {
    let mut explorer = explorer();
    press(&mut explorer, KeyCode::Char('p'));
    let target = explorer
        .take_protein_request()
        .expect("a request")
        .target_chembl_id;
    explorer.protein_failed(
        &target,
        "offline: the protein for CHEMBL1862 is not in the cache",
    );
    let text = screen(&mut explorer, 90, 30);
    assert!(text.contains("is not in the cache"), "{text}");
    assert!(!explorer.protein_is_loading());

    press(&mut explorer, KeyCode::Esc);
    assert_eq!(explorer.screen, Screen::Results, "Esc returns to the rows");
    press(&mut explorer, KeyCode::Char('p'));
    assert!(
        explorer.take_protein_request().is_some(),
        "a failed lookup can be tried again"
    );
}

#[test]
fn the_protein_screen_opens_from_the_records_and_returns_there() {
    let mut explorer = explorer();
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Enter);
    assert_eq!(explorer.screen, Screen::Details);
    press(&mut explorer, KeyCode::Char('p'));
    assert_eq!(explorer.screen, Screen::Protein);
    let info = abl1_protein(&explorer);
    explorer.put_protein("CHEMBL1862", info);

    // The sequence is long, so it scrolls, and stops at its end.
    let first = screen(&mut explorer, 80, 24);
    press(&mut explorer, KeyCode::PageDown);
    let scrolled = screen(&mut explorer, 80, 24);
    assert_ne!(first, scrolled, "PageDown moves down the sequence");
    press(&mut explorer, KeyCode::End);
    let last = screen(&mut explorer, 80, 24);
    press(&mut explorer, KeyCode::End);
    assert_eq!(last, screen(&mut explorer, 80, 24), "the end is the end");
    assert!(last.contains("doi:10.1093/nar/gkae1010"), "{last}");

    press(&mut explorer, KeyCode::Esc);
    assert_eq!(explorer.screen, Screen::Details, "back to where it opened");
}

#[test]
fn the_protein_screen_fits_every_window_size() {
    let mut explorer = explorer();
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Char('p'));
    let info = abl1_protein(&explorer);
    explorer.put_protein("CHEMBL1862", info);
    for (width, height) in [
        (MIN_WIDTH, MIN_HEIGHT),
        (80, 24),
        (120, 30),
        (300, 90),
        (1, 1),
        (10, 3),
    ] {
        screen(&mut explorer, width, height);
    }
    let narrow = screen(&mut explorer, MIN_WIDTH, MIN_HEIGHT);
    assert!(narrow.contains("ABL1"), "{narrow}");
}

#[test]
fn warnings_about_the_data_are_shown_at_every_size() {
    let mut loaded = loaded();
    loaded.warnings = (1..=6)
        .map(|i| format!("Warning number {i} about these records, long enough to need wrapping."))
        .collect();
    let mut explorer = Explorer::new(loaded, Filters::default());
    let text = screen(&mut explorer, MIN_WIDTH, MIN_HEIGHT);
    assert!(text.contains("More warnings about these records"), "{text}");
    let text = screen(&mut explorer, 80, 40);
    assert!(text.contains("! Warning number 1"), "{text}");
    press(&mut explorer, KeyCode::Char('?'));
    press(&mut explorer, KeyCode::Char('G'));
    press(&mut explorer, KeyCode::PageUp);
    let text = screen(&mut explorer, 80, 40);
    assert!(text.contains("! Warning number 6"), "{text}");
}

#[test]
fn a_compound_without_records_can_be_opened() {
    let mut loaded = loaded();
    loaded.records.clear();
    let mut explorer = Explorer::new(loaded, Filters::default());
    let text = screen(&mut explorer, 80, 24);
    assert!(
        text.contains("ChEMBL has no Ki, Kd, IC50 or EC50"),
        "{text}"
    );
    for key in "jG?".chars() {
        press(&mut explorer, KeyCode::Char(key));
        screen(&mut explorer, 80, 24);
    }
}

#[test]
fn no_window_size_makes_drawing_panic() {
    let mut explorer = explorer();
    for keys in ["", "f", "f", "?"] {
        type_keys(&mut explorer, keys);
        for (width, height) in [(1, 1), (10, 3), (MIN_WIDTH - 1, 40), (200, MIN_HEIGHT - 1)] {
            screen(&mut explorer, width, height);
        }
        for (width, height) in [(MIN_WIDTH, MIN_HEIGHT), (80, 24), (136, 20), (300, 90)] {
            screen(&mut explorer, width, height);
        }
    }
    let text = screen(&mut explorer, 40, 10);
    assert!(text.contains("too small"), "{text}");
}

#[test]
fn quitting_works_from_every_screen() {
    for keys in ["", "f", "?"] {
        let mut explorer = explorer();
        type_keys(&mut explorer, keys);
        press(&mut explorer, KeyCode::Char('q'));
        assert!(explorer.quit, "after `{keys}`");
    }
    let mut explorer = explorer();
    press(&mut explorer, KeyCode::Char('/'));
    explorer.handle_key(KeyEvent::new(KeyCode::Char('c'), KeyModifiers::CONTROL));
    assert!(explorer.quit, "Ctrl+C quits even while typing");
}

#[test]
fn loading_shows_progress_and_how_to_quit() {
    let mut terminal = Terminal::new(TestBackend::new(60, 12)).expect("terminal");
    terminal
        .draw(|frame| {
            draw_loading(
                frame,
                "imatinib",
                "1000 / 2696 records",
                Duration::from_secs(12),
            )
        })
        .expect("draw");
    let text = terminal.backend().to_string();
    for expected in ["Loading imatinib", "1000 / 2696 records", "12 s", "q quit"] {
        assert!(text.contains(expected), "{text}");
    }
}

/// `cargo test --test tui -- --ignored --nocapture print_screens`
#[test]
#[ignore = "prints the screens for a person to look at"]
fn print_screens() {
    let mut explorer = explorer();
    println!("{}", screen(&mut explorer, 80, 24));
    println!("{}", screen(&mut explorer, 160, 24));
    press(&mut explorer, KeyCode::Char('f'));
    println!("{}", screen(&mut explorer, 80, 30));
    press(&mut explorer, KeyCode::Esc);
    press(&mut explorer, KeyCode::Enter);
    println!("{}", screen(&mut explorer, 80, 24));
    press(&mut explorer, KeyCode::Char('?'));
    println!("{}", screen(&mut explorer, 80, 24));
    press(&mut explorer, KeyCode::Esc);
    press(&mut explorer, KeyCode::Esc);
    select_abl1_variant(&mut explorer, Some("T315I"));
    press(&mut explorer, KeyCode::Char('p'));
    println!("{}", screen(&mut explorer, 100, 20));
    let info = abl1_protein(&explorer);
    explorer.put_protein("CHEMBL1862", info);
    println!("{}", screen(&mut explorer, 100, 34));
}

/// The default sort is the table's own order: within a section each target's
/// rows stay together, with Ki and Kd before IC50 and EC50, which is what the
/// help screen promises. Sorting by n alone would put an IC50 of six
/// measurements above the Ki of the same target.
#[test]
fn the_default_sort_keeps_a_targets_rows_together_with_ki_first() {
    let explorer = explorer();
    assert_eq!(explorer.sort, Sort::SampleSize);
    let groups: Vec<_> = explorer
        .rows
        .iter()
        .map(|&i| &explorer.analysis.groups[i])
        .collect();

    // A target appears in one block only.
    let mut seen: Vec<(&str, Option<&str>)> = Vec::new();
    for pair in groups.windows(2) {
        fn target(g: &ActivityGroup) -> (&str, Option<&str>) {
            (g.key.target.chembl_id.as_str(), g.key.variant.as_deref())
        }
        if target(pair[0]) != target(pair[1]) {
            seen.push(target(pair[0]));
            assert!(
                !seen.contains(&target(pair[1])),
                "{:?} appears in two separate blocks",
                target(pair[1])
            );
        } else {
            // Inside one target: binding constants before functional ones.
            let rank = |g: &chembl_terminal::analysis::ActivityGroup| match g
                .key
                .standard_type
                .to_ascii_uppercase()
                .as_str()
            {
                "KI" => 0,
                "KD" => 1,
                "IC50" => 2,
                "EC50" => 3,
                _ => 4,
            };
            assert!(
                rank(pair[0]) <= rank(pair[1]),
                "{} before {} for the same target",
                pair[1].key.standard_type,
                pair[0].key.standard_type
            );
        }
    }

    // The fixture holds exactly that case: ABL1 Ki above ABL1 IC50, though
    // the IC50 row has the larger sample.
    let abl1: Vec<&_> = groups
        .iter()
        .filter(|g| g.key.target.chembl_id == "CHEMBL1862" && g.key.variant.is_none())
        .collect();
    let ki = abl1
        .iter()
        .position(|g| g.key.standard_type == "Ki")
        .expect("a Ki row");
    let ic50 = abl1
        .iter()
        .position(|g| g.key.standard_type == "IC50")
        .expect("an IC50 row");
    assert!(ki < ic50, "Ki must come before IC50");
    assert!(
        abl1[ic50].summary.as_ref().map_or(0, |s| s.n)
            > abl1[ki].summary.as_ref().map_or(0, |s| s.n),
        "the IC50 row has the larger sample, so n alone would have ranked it first"
    );
}
