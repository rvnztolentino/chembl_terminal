//! The interactive explorer, driven by keys and drawn to an in-memory
//! terminal, over records captured from ChEMBL.

#[path = "../crates/chembl_api/tests/support/mod.rs"]
mod support;

use std::time::Duration;

use chembl_api::{ChemblClient, ClientConfig};
use chembl_terminal::analysis::{CensoredPolicy, Filters};
use chembl_terminal::app::{Loaded, RunOptions, load_compound};
use chembl_terminal::ui::tui::state::{Explorer, FilterItem, Screen, Sort};
use chembl_terminal::ui::tui::view::{MIN_HEIGHT, MIN_WIDTH, draw, draw_loading};
use chembl_terminal::util::format_value;
use ratatui::Terminal;
use ratatui::backend::TestBackend;
use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};
use support::TestServer;

fn loaded() -> Loaded {
    let server = TestServer::start_with_fixtures();
    let mut client = ChemblClient::new(ClientConfig {
        base_url: server.base_url(),
        min_request_interval: Duration::from_millis(1),
        ..ClientConfig::default()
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
            "Duplicates: counted",
            "Sort: N, largest first",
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
        // The hand-checked ABL1 group: seven values, median 98, 38 to 1100.
        assert!(
            text.contains("IC50 median 98.0 nM from 7 values"),
            "at {width} columns:\n{text}"
        );
        assert!(text.contains("range 38.0–1100"), "{text}");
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
    let mut finished = Vec::new();
    for pair in groups.windows(2) {
        let block = |i: usize| (&pair[i].key.standard_type, &pair[i].key.units);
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
        text.contains("7 records · ✓ 7 counted in the median · – 0 left out"),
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
}
