//! Command-line surface.

use std::path::PathBuf;

use clap::{Args, Parser, Subcommand, ValueEnum};

use chembl_api::DEFAULT_BASE_URL;
use chembl_api::{AssayType, canonical_standard_type};
use chembl_terminal::analysis::{CensoredPolicy, Filters};
use chembl_terminal::app::RunOptions;
use chembl_terminal::ui::RenderOptions;
use chembl_terminal::util::parse_duration;

const ABOUT: &str = "Explore compound–target bioactivity data from ChEMBL";

const LONG_ABOUT: &str = "Explore compound-target bioactivity data from ChEMBL.

Measurements are grouped by target, mutant form, assay type, measurement type
(Ki, Kd, IC50, EC50) and unit, and are never pooled across them. Every summary
is shown with its sample size and spread. Medians and quartiles of
concentrations are calculated on a log scale, everything else on a linear one.

Rows are split into sections by what ChEMBL calls the target: single proteins
and complexes, then chimeric proteins, then protein families and groups of
complexes, then other molecular targets such as DNA, lipids and metals, then
cells and organisms, then rows ChEMBL has not tied to an identified molecular
target (unchecked, unknown, ADMET and non-molecular), then rows whose target
type is not known. Only the first supports a statement about potency at a named
protein: a chimeric row is potency at the fusion construct rather than at either
protein alone, a family or group does not say which member was measured, and a
cell or organism row is a phenotypic readout. --limit applies to each section. A
target's own rows stay together, with Ki and Kd before IC50 and EC50.

IC50 and EC50 depend on the conditions of the assay that produced them: for a
kinase on the ATP concentration (Cheng-Prusoff), for cells on seeding density
and incubation time. Ki and Kd do not. Km is a substrate constant, not a
potency, and is never ranked with Ki. The pCHEMBL column is ChEMBL's own
pchembl_value, never computed here.

Records that report a bound ('>' or '<') are flagged, never treated as exact
values, and missing data is counted rather than filled in. A record ChEMBL
reports as inactive is counted as a result of its own, not as a missing value.
When fewer than half of a row's records gave a measurable number, the rest
reporting a bound or an inactive result, the row is marked as summarised from
the measurable minority, which reads more potent than the row as a whole; a row
whose values span more than 100-fold is marked as too widely spread for a
median. A value ChEMBL records without units keeps a row of its own, never
counted in a row that has one. Potential duplicates and records with a ChEMBL warning are
counted but left out of the summaries. Every filter in force is printed above
the results.

ChEMBL matches a measurement type's spelling exactly, capital letters included.
Known types are corrected (gi50 becomes GI50); anything else is sent as typed,
and the notes say so when nothing comes back.";

const AFTER_HELP: &str = "Data from ChEMBL (EMBL-EBI), CC BY-SA 3.0 Unported.
See the README for the licence and the citations ChEMBL asks for.";

#[derive(Debug, Parser)]
#[command(
    name = "chembl",
    version,
    about = ABOUT,
    long_about = LONG_ABOUT,
    after_help = AFTER_HELP,
    subcommand_negates_reqs = true,
    args_conflicts_with_subcommands = true
)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Option<Command>,

    #[command(flatten)]
    pub compound: CompoundArgs,
}

#[derive(Debug, Subcommand)]
pub enum Command {
    /// Explore a compound's results interactively.
    ///
    /// Press `p` on a row for the protein behind that target, with the
    /// mutations in the records marked on its sequence. Sequences and
    /// descriptions come from UniProt (CC BY 4.0); everything else comes
    /// from ChEMBL.
    Tui {
        /// Compound name, trade name or ChEMBL ID (e.g. imatinib, CHEMBL941).
        #[arg(value_name = "COMPOUND")]
        query: String,

        #[command(flatten)]
        source: SourceArgs,
    },
    /// Inspect or clear the local cache.
    Cache {
        #[command(subcommand)]
        action: CacheAction,

        /// Cache file to use.
        #[arg(long, value_name = "FILE", global = true)]
        cache_path: Option<PathBuf>,
    },
    /// Ask ChEMBL which release it is currently serving.
    Status {
        #[arg(long, value_name = "URL", default_value = DEFAULT_BASE_URL)]
        api_base: String,
    },
}

#[derive(Debug, Subcommand)]
pub enum CacheAction {
    /// Show what is cached and how old it is.
    Status,
    /// Delete every cached compound and activity.
    Clear,
}

#[derive(Debug, Args)]
pub struct CompoundArgs {
    /// Compound name, trade name or ChEMBL ID (e.g. imatinib, CHEMBL941).
    #[arg(value_name = "COMPOUND")]
    pub query: Option<String>,

    /// Emit JSON instead of text.
    #[arg(long)]
    pub json: bool,

    /// Measurement types to keep, or `all` (never pooled with one another).
    #[arg(
        long,
        value_name = "LIST",
        value_delimiter = ',',
        default_value = "Ki,Kd,IC50,EC50"
    )]
    pub activity_type: Vec<String>,

    /// Assay types to keep: B, F, A, T, P, U, or `all`.
    #[arg(
        long,
        value_name = "LIST",
        value_delimiter = ',',
        default_value = "all"
    )]
    pub assay_type: Vec<String>,

    /// Keep only targets from this organism, e.g. "Homo sapiens".
    #[arg(long, value_name = "NAME")]
    pub organism: Option<String>,

    /// What to do with records reporting a bound ('>' or '<').
    #[arg(long, value_enum, default_value_t = CensoredArg::Flag)]
    pub censored: CensoredArg,

    /// Let records carrying a ChEMBL data-validity warning into the summaries.
    #[arg(long)]
    pub include_flagged: bool,

    /// Let records ChEMBL marks as potential duplicates into the summaries.
    #[arg(long)]
    pub include_duplicates: bool,

    /// Maximum number of groups to print.
    #[arg(long, value_name = "N", default_value_t = 25)]
    pub limit: usize,

    /// Also list the measurements behind each group: value, year, assay, tested
    /// form, and why any was left out. With --json, every record is included.
    #[arg(long)]
    pub show_records: bool,

    /// Add a CONF column with ChEMBL's assay confidence (0 to 9) for the rows
    /// shown, and with =MIN show only rows scored MIN or more.
    ///
    /// Off by default: it asks ChEMBL about the assays behind the rows on
    /// show, not the whole compound, so an ordinary lookup stays as fast as
    /// it was. The answers are cached. With a minimum, a section is scored
    /// row by row until --limit rows pass, so no row is shown without a
    /// score. A row whose score ChEMBL does not give is shown as '?' and is
    /// never hidden: no score is not a low score. The interactive view does
    /// not have this flag.
    #[arg(
        long,
        value_name = "MIN",
        num_args = 0..=1,
        require_equals = true,
        default_missing_value = "0",
        value_parser = clap::value_parser!(i64).range(0..=9)
    )]
    pub assay_confidence: Option<i64>,

    #[command(flatten)]
    pub source: SourceArgs,

    /// Suppress progress messages on stderr.
    #[arg(long, short = 'q')]
    pub quiet: bool,
}

/// Where the records come from: shared by the plain command and `tui`.
#[derive(Debug, Args)]
pub struct SourceArgs {
    /// Stop after this many activity records.
    #[arg(long, value_name = "N", default_value_t = 5_000)]
    pub max_records: usize,

    /// Refetch when the cached copy is older than this (e.g. 12h, 7d).
    #[arg(long, value_name = "DURATION", default_value = "7d")]
    pub max_age: String,

    /// Use only the cache; never touch the network.
    #[arg(long)]
    pub offline: bool,

    /// Ignore the cached copy and fetch from ChEMBL.
    #[arg(long, conflicts_with = "offline")]
    pub refresh: bool,

    /// Do not read from or write to the cache.
    #[arg(long, conflicts_with_all = ["offline", "cache_path"])]
    pub no_cache: bool,

    /// Cache file to use.
    #[arg(long, value_name = "FILE")]
    pub cache_path: Option<PathBuf>,

    /// Retries after a 429 or 5xx, each waiting twice as long as the last.
    #[arg(long, value_name = "N", default_value_t = 3)]
    pub max_retries: u32,

    /// ChEMBL API base URL (https, or http on localhost for testing). Any
    /// other than ChEMBL's own keeps its records in a separate cache file.
    #[arg(long, value_name = "URL", default_value = DEFAULT_BASE_URL)]
    pub api_base: String,
}

impl SourceArgs {
    pub fn to_run_options(&self, filters: Filters) -> Result<RunOptions, String> {
        if self.max_records == 0 {
            return Err("--max-records must be at least 1".to_string());
        }
        Ok(RunOptions {
            filters,
            max_records: self.max_records,
            max_age: parse_duration(&self.max_age)?,
            offline: self.offline,
            refresh: self.refresh,
            no_cache: self.no_cache,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum CensoredArg {
    /// Keep them, count them, never summarise them.
    Flag,
    /// Remove them from the analysis.
    Drop,
    /// Show only censored records.
    Only,
}

impl From<CensoredArg> for CensoredPolicy {
    fn from(value: CensoredArg) -> Self {
        match value {
            CensoredArg::Flag => Self::Flag,
            CensoredArg::Drop => Self::Drop,
            CensoredArg::Only => Self::Only,
        }
    }
}

impl CompoundArgs {
    /// Translate the flags into the filters and run options the core uses.
    pub fn to_run_options(&self) -> Result<RunOptions, String> {
        // ChEMBL matches `standard_type` case sensitively, so the common types
        // get its spelling. Any other type is sent as typed, not guessed at.
        let activity_types = if means_all(&self.activity_type) {
            Vec::new()
        } else {
            self.activity_type
                .iter()
                .map(|t| canonical_standard_type(t).to_string())
                .filter(|t| !t.is_empty())
                .collect()
        };

        let mut assay_types = Vec::new();
        if !means_all(&self.assay_type) {
            for raw in &self.assay_type {
                let trimmed = raw.trim();
                if trimmed.is_empty() {
                    continue;
                }
                let parsed = AssayType::from_code(trimmed);
                if matches!(parsed, AssayType::Other(_)) {
                    return Err(format!(
                        "`{trimmed}` is not a ChEMBL assay type (expected B, F, A, T, P, U or all)"
                    ));
                }
                if !assay_types.contains(&parsed) {
                    assay_types.push(parsed);
                }
            }
        }

        if self.limit == 0 {
            return Err("--limit must be at least 1".to_string());
        }

        self.source.to_run_options(Filters {
            activity_types,
            assay_types,
            organism: self
                .organism
                .as_ref()
                .map(|o| o.trim().to_string())
                .filter(|o| !o.is_empty()),
            censored: self.censored.into(),
            include_validity_flagged: self.include_flagged,
            include_potential_duplicates: self.include_duplicates,
        })
    }

    /// `width` is the terminal's, or `None` when printing to a file or pipe.
    pub fn to_render_options(&self, width: Option<usize>) -> RenderOptions {
        RenderOptions {
            width,
            limit: self.limit,
            show_records: self.show_records,
            ..RenderOptions::default()
        }
    }
}

fn means_all(values: &[String]) -> bool {
    values.is_empty() || values.iter().any(|v| v.trim().eq_ignore_ascii_case("all"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::CommandFactory;

    #[test]
    fn clap_definition_is_valid() {
        Cli::command().debug_assert();
    }

    #[test]
    fn a_bare_compound_is_accepted() {
        let cli = Cli::try_parse_from(["chembl", "imatinib"]).expect("parse");
        assert_eq!(cli.compound.query.as_deref(), Some("imatinib"));
        assert!(cli.command.is_none());
        assert!(!cli.compound.json);
    }

    #[test]
    fn defaults_keep_the_four_affinity_types_and_flag_censored() {
        let cli = Cli::try_parse_from(["chembl", "CHEMBL941"]).expect("parse");
        let options = cli.compound.to_run_options().expect("options");
        assert_eq!(
            options.filters.activity_types,
            vec!["Ki", "Kd", "IC50", "EC50"],
            "ChEMBL's own spelling must reach the API, which matches case sensitively"
        );
        assert_eq!(options.filters.censored, CensoredPolicy::Flag);
        assert!(options.filters.assay_types.is_empty());
        assert!(!options.filters.include_validity_flagged);
        assert!(!options.filters.include_potential_duplicates);
        assert_eq!(options.max_age.as_secs(), 7 * 86_400);
    }

    #[test]
    fn filters_can_be_switched_from_the_command_line() {
        let cli = Cli::try_parse_from([
            "chembl",
            "imatinib",
            "--activity-type",
            "Ki",
            "--assay-type",
            "B,F",
            "--organism",
            "Homo sapiens",
            "--censored",
            "drop",
            "--include-flagged",
            "--include-duplicates",
            "--max-age",
            "12h",
        ])
        .expect("parse");
        let options = cli.compound.to_run_options().expect("options");
        assert_eq!(options.filters.activity_types, vec!["Ki"]);
        assert_eq!(
            options.filters.assay_types,
            vec![AssayType::Binding, AssayType::Functional]
        );
        assert_eq!(options.filters.organism.as_deref(), Some("Homo sapiens"));
        assert_eq!(options.filters.censored, CensoredPolicy::Drop);
        assert!(options.filters.include_validity_flagged);
        assert!(options.filters.include_potential_duplicates);
        assert_eq!(options.max_age.as_secs(), 12 * 3_600);
    }

    #[test]
    fn retries_default_to_three_and_can_be_turned_off() {
        let cli = Cli::try_parse_from(["chembl", "x"]).expect("parse");
        assert_eq!(cli.compound.source.max_retries, 3);
        let cli = Cli::try_parse_from(["chembl", "x", "--max-retries", "0"]).expect("parse");
        assert_eq!(cli.compound.source.max_retries, 0);
    }

    #[test]
    fn known_types_get_chembls_spelling_and_others_stay_as_typed() {
        let cli = Cli::try_parse_from(["chembl", "x", "--activity-type", "ki,ic50,POTENCY,ratio"])
            .expect("parse");
        let options = cli.compound.to_run_options().expect("options");
        assert_eq!(
            options.filters.activity_types,
            ["Ki", "IC50", "Potency", "ratio"]
        );
    }

    #[test]
    fn all_means_no_filter() {
        let cli =
            Cli::try_parse_from(["chembl", "imatinib", "--activity-type", "all"]).expect("parse");
        let options = cli.compound.to_run_options().expect("options");
        assert!(options.filters.activity_types.is_empty());
    }

    #[test]
    fn bad_input_is_rejected_with_a_message() {
        let cli = Cli::try_parse_from(["chembl", "x", "--assay-type", "Z"]).expect("parse");
        assert!(cli.compound.to_run_options().is_err());

        let cli = Cli::try_parse_from(["chembl", "x", "--max-records", "0"]).expect("parse");
        assert!(cli.compound.to_run_options().is_err());

        let cli = Cli::try_parse_from(["chembl", "x", "--max-age", "soon"]).expect("parse");
        assert!(cli.compound.to_run_options().is_err());
    }

    #[test]
    fn offline_and_refresh_cannot_both_be_asked_for() {
        assert!(Cli::try_parse_from(["chembl", "x", "--offline", "--refresh"]).is_err());
        assert!(Cli::try_parse_from(["chembl", "x", "--offline", "--no-cache"]).is_err());
    }

    #[test]
    fn cache_subcommands_parse() {
        let cli = Cli::try_parse_from(["chembl", "cache", "status"]).expect("parse");
        assert!(matches!(
            cli.command,
            Some(Command::Cache {
                action: CacheAction::Status,
                ..
            })
        ));
        let cli = Cli::try_parse_from(["chembl", "cache", "clear"]).expect("parse");
        assert!(matches!(
            cli.command,
            Some(Command::Cache {
                action: CacheAction::Clear,
                ..
            })
        ));
    }
}
