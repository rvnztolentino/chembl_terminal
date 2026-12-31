//! What the explorer is showing, and how keys change it.
//!
//! Nothing here draws or touches a terminal, so every key can be tested by
//! calling [`Explorer::handle_key`].

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, HashSet};

use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};
use ratatui::widgets::{ListState, TableState};

use crate::analysis::{
    ActivityGroup, Analysis, CensoredPolicy, Filters, GroupKey, GroupRecord, analyse,
    compare_optional, group_records, type_rank,
};
use crate::app::{Loaded, ProteinInfo, variants_for_target};
use crate::util::canonical_activity_type;
use chembl_api::{ActivityRecord, AssayType};

/// What is on screen. Help and the filter menu lie over what was there before.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Screen {
    Results,
    /// Typing a search; the results update as you type.
    Search,
    Filters,
    Details,
    /// The protein behind the selected row: its description, its sequence,
    /// and where the mutations sit on it.
    Protein,
    Help,
}

/// Row order in the results table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sort {
    /// Table order: within a section, the target with the largest sample
    /// first, with that target's own rows kept together.
    SampleSize,
    Target,
    /// Lowest median first, but only among rows with the same measurement
    /// type and unit: ranking a Ki against an IC50 would mean nothing.
    Median,
}

impl Sort {
    fn next(self) -> Self {
        match self {
            Self::SampleSize => Self::Target,
            Self::Target => Self::Median,
            Self::Median => Self::SampleSize,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::SampleSize => "N, largest first (a target's rows together)",
            Self::Target => "target name",
            Self::Median => "median, lowest first within each type and unit",
        }
    }
}

/// One switch in the filter menu.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FilterItem {
    ActivityType(String),
    AssayType(AssayType),
    Censored(CensoredPolicy),
    ValidityFlagged,
    Duplicates,
    /// `None` is "all organisms".
    Organism(Option<String>),
}

/// What the protein screen is waiting for, if anything.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ProteinRequest {
    pub target_chembl_id: String,
    /// `(mutation, accession)` pairs for that target, from the records.
    pub variants: Vec<(String, Option<String>)>,
}

pub struct Explorer {
    pub loaded: Loaded,
    pub analysis: Analysis,
    pub filters: Filters,
    defaults: Filters,
    /// Filter choices, each with how many loaded records it covers.
    pub items: Vec<(FilterItem, usize)>,
    pub screen: Screen,
    /// Where Help returns to.
    behind_help: Screen,
    pub search: String,
    pub sort: Sort,
    /// Indices into `analysis.groups`, in display order.
    pub rows: Vec<usize>,
    pub table: TableState,
    pub menu: ListState,
    pub details: TableState,
    pub help_scroll: usize,
    /// Rows that fit on screen, set while drawing and used by PgUp/PgDn.
    pub page: usize,
    /// Set when a key could not do what was asked.
    pub message: Option<&'static str>,
    pub quit: bool,
    /// Protein data already fetched, by target ChEMBL ID.
    proteins: HashMap<String, ProteinInfo>,
    /// Which target the protein screen is showing.
    pub protein_target: Option<String>,
    /// Targets whose fetch has not come back yet.
    proteins_loading: HashSet<String>,
    /// Why a target's last fetch failed.
    protein_errors: HashMap<String, String>,
    pub protein_scroll: usize,
    /// Whether the protein screen shows UniProt's whole description.
    pub whole_description: bool,
    /// A fetch for the runner to perform. Taken with
    /// [`Explorer::take_protein_request`].
    protein_request: Option<ProteinRequest>,
    /// Where the protein screen returns to.
    behind_protein: Screen,
}

impl Explorer {
    pub fn new(loaded: Loaded, filters: Filters) -> Self {
        let analysis = analyse(
            &loaded.records,
            &loaded.compound.chembl_id,
            &loaded.target_kinds,
            &filters,
        );
        let items = filter_items(&loaded.records, &filters);
        let mut explorer = Self {
            loaded,
            analysis,
            defaults: filters.clone(),
            filters,
            items,
            screen: Screen::Results,
            behind_help: Screen::Results,
            search: String::new(),
            sort: Sort::SampleSize,
            rows: Vec::new(),
            table: TableState::default(),
            menu: ListState::default().with_selected(Some(0)),
            details: TableState::default(),
            help_scroll: 0,
            page: 10,
            message: None,
            quit: false,
            proteins: HashMap::new(),
            protein_target: None,
            proteins_loading: HashSet::new(),
            protein_errors: HashMap::new(),
            protein_scroll: 0,
            whole_description: false,
            protein_request: None,
            behind_protein: Screen::Results,
        };
        explorer.arrange(None);
        explorer
    }

    // ------------------------------------------------------------- proteins

    /// The protein data on show, once it has arrived.
    pub fn protein_info(&self) -> Option<&ProteinInfo> {
        self.proteins.get(self.protein_target.as_deref()?)
    }

    /// Whether the protein on show is still being fetched.
    pub fn protein_is_loading(&self) -> bool {
        let target = self.protein_target.as_deref();
        target.is_some_and(|target| self.proteins_loading.contains(target))
    }

    /// Why the protein on show could not be fetched.
    pub fn protein_error(&self) -> Option<&str> {
        let error = self.protein_errors.get(self.protein_target.as_deref()?)?;
        Some(error)
    }

    /// A fetch the runner should perform, if one is pending.
    pub fn take_protein_request(&mut self) -> Option<ProteinRequest> {
        self.protein_request.take()
    }

    /// Hand finished protein data to the explorer.
    pub fn put_protein(&mut self, target_chembl_id: &str, info: ProteinInfo) {
        self.proteins_loading.remove(target_chembl_id);
        self.protein_errors.remove(target_chembl_id);
        self.proteins.insert(target_chembl_id.to_string(), info);
    }

    /// Report a failed fetch, which the protein screen then explains.
    pub fn protein_failed(&mut self, target_chembl_id: &str, message: impl Into<String>) {
        self.proteins_loading.remove(target_chembl_id);
        self.protein_errors
            .insert(target_chembl_id.to_string(), message.into());
    }

    /// Open the protein screen for the selected row, fetching if needed.
    fn open_protein(&mut self) {
        let Some(group) = self.selected_group() else {
            self.message = Some("Select a row first.");
            return;
        };
        let target_chembl_id = group.key.target.chembl_id.clone();
        self.behind_protein = self.screen;
        self.screen = Screen::Protein;
        self.protein_scroll = 0;
        self.protein_target = Some(target_chembl_id.clone());
        // Already here, or already on its way.
        if self.proteins.contains_key(&target_chembl_id)
            || !self.proteins_loading.insert(target_chembl_id.clone())
        {
            return;
        }
        self.protein_errors.remove(&target_chembl_id);
        self.protein_request = Some(ProteinRequest {
            variants: variants_for_target(&self.loaded.records, &target_chembl_id),
            target_chembl_id,
        });
    }

    /// The mutant form of the selected row, which the sequence marks out.
    pub fn selected_variant(&self) -> Option<&str> {
        self.selected_group()?.key.variant.as_deref()
    }

    /// The screen under the help text, or the current one.
    pub fn base_screen(&self) -> Screen {
        match self.screen {
            Screen::Help => self.behind_help,
            other => other,
        }
    }

    pub fn selected_group(&self) -> Option<&ActivityGroup> {
        let row = self.table.selected()?;
        self.analysis.groups.get(*self.rows.get(row)?)
    }

    /// Groups the search is hiding.
    pub fn hidden_by_search(&self) -> usize {
        self.analysis.groups.len() - self.rows.len()
    }

    /// Records behind the selected row: those in the median first, by value.
    pub fn detail_rows(&self) -> Vec<GroupRecord<'_>> {
        self.selected_group().map_or_else(Vec::new, |group| {
            group_records(group, &self.loaded.records, &self.filters)
        })
    }

    pub fn is_on(&self, item: &FilterItem) -> bool {
        match item {
            FilterItem::ActivityType(name) => self
                .filters
                .activity_types
                .iter()
                .any(|t| t.eq_ignore_ascii_case(name)),
            FilterItem::AssayType(kind) => {
                self.filters.assay_types.is_empty() || self.filters.assay_types.contains(kind)
            }
            FilterItem::Censored(policy) => self.filters.censored == *policy,
            FilterItem::ValidityFlagged => self.filters.include_validity_flagged,
            FilterItem::Duplicates => self.filters.include_potential_duplicates,
            FilterItem::Organism(name) => self.filters.organism == *name,
        }
    }

    pub fn handle_key(&mut self, key: KeyEvent) {
        self.message = None;
        if key.modifiers.contains(KeyModifiers::CONTROL) {
            if key.code == KeyCode::Char('c') {
                self.quit = true;
            }
            return;
        }
        // While typing a search, letters are text rather than commands.
        if self.screen == Screen::Search {
            return self.search_key(key.code);
        }
        match key.code {
            KeyCode::Char('q') => self.quit = true,
            KeyCode::Char('?') if self.screen != Screen::Help => {
                self.behind_help = self.screen;
                self.help_scroll = 0;
                self.screen = Screen::Help;
            }
            code => match self.screen {
                Screen::Results => self.results_key(code),
                Screen::Filters => self.filters_key(code),
                Screen::Details => self.details_key(code),
                Screen::Protein => self.protein_key(code),
                Screen::Help => self.help_key(code),
                Screen::Search => {}
            },
        }
    }

    fn results_key(&mut self, code: KeyCode) {
        match code {
            KeyCode::Enter if self.selected_group().is_some() => {
                self.details = TableState::default().with_selected(Some(0));
                self.screen = Screen::Details;
            }
            KeyCode::Esc if !self.search.is_empty() => {
                self.search.clear();
                self.rearrange();
            }
            KeyCode::Char('/') => self.screen = Screen::Search,
            KeyCode::Char('p') => self.open_protein(),
            KeyCode::Char('f') => self.screen = Screen::Filters,
            KeyCode::Char('r') => self.reset(),
            KeyCode::Char('s') => {
                self.sort = self.sort.next();
                self.rearrange();
            }
            code => {
                let next = moved(self.table.selected(), code, self.rows.len(), self.page);
                self.table.select(next);
            }
        }
    }

    fn search_key(&mut self, code: KeyCode) {
        match code {
            KeyCode::Enter => self.screen = Screen::Results,
            KeyCode::Esc => {
                self.search.clear();
                self.screen = Screen::Results;
            }
            KeyCode::Backspace => {
                self.search.pop();
            }
            KeyCode::Char(c) => self.search.push(c),
            KeyCode::Up | KeyCode::Down | KeyCode::PageUp | KeyCode::PageDown => {
                let next = moved(self.table.selected(), code, self.rows.len(), self.page);
                self.table.select(next);
                return;
            }
            _ => return,
        }
        self.rearrange();
    }

    fn filters_key(&mut self, code: KeyCode) {
        match code {
            KeyCode::Esc | KeyCode::Char('f') => self.screen = Screen::Results,
            KeyCode::Char('r') => self.reset(),
            KeyCode::Char(' ') | KeyCode::Enter => {
                let item = self
                    .menu
                    .selected()
                    .and_then(|i| self.items.get(i))
                    .map(|(item, _)| item.clone());
                if let Some(item) = item {
                    self.toggle(&item);
                }
            }
            code => {
                let next = moved(self.menu.selected(), code, self.items.len(), self.page);
                self.menu.select(next);
            }
        }
    }

    fn details_key(&mut self, code: KeyCode) {
        match code {
            KeyCode::Esc => self.screen = Screen::Results,
            KeyCode::Char('p') => self.open_protein(),
            code => {
                let len = self.selected_group().map_or(0, |g| g.n_records);
                let next = moved(self.details.selected(), code, len, self.page);
                self.details.select(next);
            }
        }
    }

    fn protein_key(&mut self, code: KeyCode) {
        match code {
            KeyCode::Esc | KeyCode::Char('p') => self.screen = self.behind_protein,
            KeyCode::Char('m') => self.whole_description = !self.whole_description,
            KeyCode::Down | KeyCode::Char('j') => self.protein_scroll += 1,
            KeyCode::Up | KeyCode::Char('k') => {
                self.protein_scroll = self.protein_scroll.saturating_sub(1);
            }
            KeyCode::PageDown => self.protein_scroll += self.page,
            KeyCode::PageUp => self.protein_scroll = self.protein_scroll.saturating_sub(self.page),
            KeyCode::Home | KeyCode::Char('g') => self.protein_scroll = 0,
            // Drawing clamps this to the last page.
            KeyCode::End | KeyCode::Char('G') => self.protein_scroll = usize::MAX / 2,
            _ => {}
        }
    }

    fn help_key(&mut self, code: KeyCode) {
        match code {
            KeyCode::Esc | KeyCode::Char('?') => self.screen = self.behind_help,
            KeyCode::Down | KeyCode::Char('j') => self.help_scroll += 1,
            KeyCode::Up | KeyCode::Char('k') => {
                self.help_scroll = self.help_scroll.saturating_sub(1);
            }
            KeyCode::PageDown => self.help_scroll += self.page,
            KeyCode::PageUp => self.help_scroll = self.help_scroll.saturating_sub(self.page),
            KeyCode::Home | KeyCode::Char('g') => self.help_scroll = 0,
            // Drawing clamps this to the last page.
            KeyCode::End | KeyCode::Char('G') => self.help_scroll = usize::MAX / 2,
            _ => {}
        }
    }

    fn reset(&mut self) {
        self.filters = self.defaults.clone();
        self.search.clear();
        self.refilter();
    }

    fn toggle(&mut self, item: &FilterItem) {
        match item {
            FilterItem::ActivityType(name) => {
                let types = &mut self.filters.activity_types;
                if let Some(at) = types.iter().position(|t| t.eq_ignore_ascii_case(name)) {
                    // An empty list means "all" to the filters, so the last
                    // type cannot be switched off.
                    if types.len() == 1 {
                        self.message = Some("At least one measurement type has to stay on.");
                        return;
                    }
                    types.remove(at);
                } else {
                    types.push(name.clone());
                    // Keep the display order steady however types are toggled.
                    let order = &self.defaults.activity_types;
                    types.sort_by_key(|t| order.iter().position(|o| o == t));
                }
            }
            FilterItem::AssayType(kind) => {
                let present: Vec<AssayType> = self
                    .items
                    .iter()
                    .filter_map(|(item, _)| match item {
                        FilterItem::AssayType(kind) => Some(kind.clone()),
                        _ => None,
                    })
                    .collect();
                let chosen: Vec<AssayType> = present
                    .iter()
                    .filter(|candidate| {
                        let on = self.is_on(&FilterItem::AssayType((*candidate).clone()));
                        if *candidate == kind { !on } else { on }
                    })
                    .cloned()
                    .collect();
                if chosen.is_empty() {
                    self.message = Some("At least one assay type has to stay on.");
                    return;
                }
                // Everything on is "all", which is what an empty list means.
                self.filters.assay_types = if chosen.len() == present.len() {
                    Vec::new()
                } else {
                    chosen
                };
            }
            FilterItem::Censored(policy) => self.filters.censored = *policy,
            FilterItem::ValidityFlagged => {
                self.filters.include_validity_flagged = !self.filters.include_validity_flagged;
            }
            FilterItem::Duplicates => {
                self.filters.include_potential_duplicates =
                    !self.filters.include_potential_duplicates;
            }
            FilterItem::Organism(name) => self.filters.organism = name.clone(),
        }
        self.refilter();
    }

    /// Recalculate everything from the records in memory.
    fn refilter(&mut self) {
        let selected = self.selected_group().map(|g| g.key.clone());
        self.analysis = analyse(
            &self.loaded.records,
            &self.loaded.compound.chembl_id,
            &self.loaded.target_kinds,
            &self.filters,
        );
        self.arrange(selected);
    }

    fn rearrange(&mut self) {
        let selected = self.selected_group().map(|g| g.key.clone());
        self.arrange(selected);
    }

    /// Apply the search and sort, keeping `selected` selected if it survives.
    fn arrange(&mut self, selected: Option<GroupKey>) {
        let groups = &self.analysis.groups;
        let needle = self.search.trim().to_lowercase();
        let mut rows: Vec<usize> = (0..groups.len())
            .filter(|&i| {
                let target = &groups[i].key.target;
                needle.is_empty()
                    || target.display_name().to_lowercase().contains(&needle)
                    || target.chembl_id.to_lowercase().contains(&needle)
                    || groups[i]
                        .key
                        .mutant_label()
                        .is_some_and(|mutant| mutant.to_lowercase().contains(&needle))
            })
            .collect();
        let sort = self.sort;
        rows.sort_by(|&a, &b| compare_groups(sort, &groups[a], &groups[b]));

        let position = selected
            .and_then(|key| rows.iter().position(|&i| groups[i].key == key))
            .unwrap_or(0);
        self.table.select(if rows.is_empty() {
            None
        } else {
            Some(position)
        });
        self.rows = rows;
    }
}

/// The selection after a movement key, kept inside `0..len`.
fn moved(current: Option<usize>, code: KeyCode, len: usize, page: usize) -> Option<usize> {
    let last = len.checked_sub(1)?;
    let at = current.unwrap_or(0).min(last);
    Some(match code {
        KeyCode::Down | KeyCode::Char('j') => (at + 1).min(last),
        KeyCode::Up | KeyCode::Char('k') => at.saturating_sub(1),
        KeyCode::PageDown => (at + page.max(1)).min(last),
        KeyCode::PageUp => at.saturating_sub(page.max(1)),
        KeyCode::Home | KeyCode::Char('g') => 0,
        KeyCode::End | KeyCode::Char('G') => last,
        _ => at,
    })
}

fn compare_groups(sort: Sort, a: &ActivityGroup, b: &ActivityGroup) -> Ordering {
    let n = |g: &ActivityGroup| g.summary.as_ref().map_or(0, |s| s.n);
    let name = |g: &ActivityGroup| g.key.target.display_name().to_lowercase();
    let kind = |g: &ActivityGroup| type_rank(&g.key.standard_type);
    // nM first, then other units by name, then no unit.
    let unit = |g: &ActivityGroup| match g.key.units.as_deref() {
        Some("nM") => (0, String::new()),
        Some(other) => (1, other.to_string()),
        None => (2, String::new()),
    };
    // Sections come first whatever the sort: a cell readout and a protein
    // measurement are not the same kind of evidence, so they are never
    // interleaved.
    let by_section = a.section.cmp(&b.section);
    if by_section != Ordering::Equal {
        return by_section;
    }
    match sort {
        // The report already arrives in this order: within a section, the
        // target with the largest sample first, each target's rows together
        // with Ki and Kd before IC50 and EC50. Sorting by n alone would
        // split a target's rows apart and put an IC50 above its own Ki, so
        // the arrival order is kept (the sort is stable).
        Sort::SampleSize => Ordering::Equal,
        Sort::Target => name(a)
            .cmp(&name(b))
            .then_with(|| a.key.target.chembl_id.cmp(&b.key.target.chembl_id))
            .then_with(|| a.key.variant.cmp(&b.key.variant))
            .then_with(|| kind(a).cmp(&kind(b)))
            .then_with(|| n(b).cmp(&n(a))),
        Sort::Median => kind(a)
            .cmp(&kind(b))
            .then_with(|| unit(a).cmp(&unit(b)))
            .then_with(|| {
                compare_optional(
                    a.summary.as_ref().map(|s| s.median),
                    b.summary.as_ref().map(|s| s.median),
                )
            }),
    }
}

/// Every switch the menu offers, counted over the records of the requested
/// measurement types.
fn filter_items(records: &[ActivityRecord], filters: &Filters) -> Vec<(FilterItem, usize)> {
    let asked_for = |record: &&ActivityRecord| filters.keeps_activity_type(&record.standard_type);
    let records: Vec<&ActivityRecord> = records.iter().filter(asked_for).collect();
    let count = |test: &dyn Fn(&ActivityRecord) -> bool| records.iter().filter(|r| test(r)).count();

    let mut items = Vec::new();
    for name in &filters.activity_types {
        items.push((
            FilterItem::ActivityType(canonical_activity_type(name)),
            count(&|r| r.standard_type == canonical_activity_type(name)),
        ));
    }

    let mut assay_types: BTreeMap<&AssayType, usize> = BTreeMap::new();
    let mut organisms: BTreeMap<&str, usize> = BTreeMap::new();
    for record in &records {
        *assay_types.entry(&record.assay_type).or_default() += 1;
        if let Some(organism) = record.target.organism.as_deref() {
            *organisms.entry(organism).or_default() += 1;
        }
    }
    for (kind, n) in assay_types {
        items.push((FilterItem::AssayType(kind.clone()), n));
    }

    let bounds = count(&|r| r.relation.is_censored());
    for policy in [
        CensoredPolicy::Flag,
        CensoredPolicy::Drop,
        CensoredPolicy::Only,
    ] {
        items.push((FilterItem::Censored(policy), bounds));
    }
    items.push((
        FilterItem::ValidityFlagged,
        count(&|r| r.data_validity_comment.is_some()),
    ));
    items.push((FilterItem::Duplicates, count(&|r| r.potential_duplicate)));

    items.push((FilterItem::Organism(None), records.len()));
    let mut organisms: Vec<(&str, usize)> = organisms.into_iter().collect();
    organisms.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(b.0)));
    for (organism, n) in organisms {
        items.push((FilterItem::Organism(Some(organism.to_string())), n));
    }
    items
}
