//! `chembl` — the command-line entry point.

mod cli;

use std::io::{IsTerminal, Write};
use std::path::PathBuf;
use std::process::ExitCode;

use clap::{CommandFactory, Parser};

use chembl_api::{ChemblClient, ClientConfig};
use chembl_terminal::app::{AppError, run_compound};
use chembl_terminal::cache::{Cache, CacheError, default_cache_path};
use chembl_terminal::ui::{json, text};
use chembl_terminal::util::{format_age, format_utc, now_unix};
use chembl_terminal::{
    ATTRIBUTION_NOTE, CITATION_DATABASE, CITATION_PRIMARY, CITATION_WEB_SERVICES, LICENSE_NAME,
    LICENSE_URL, user_agent,
};

use cli::{CacheAction, Cli, Command};

/// Exit codes, so scripts can tell the failures apart.
mod exit {
    pub const OK: u8 = 0;
    pub const FAILED: u8 = 1;
    pub const NOT_FOUND: u8 = 2;
    pub const NO_CACHED_DATA: u8 = 3;
    pub const NETWORK: u8 = 4;
    pub const USAGE: u8 = 64;
}

fn main() -> ExitCode {
    let cli = Cli::parse();

    let result = match &cli.command {
        Some(Command::Cache { action, cache_path }) => {
            run_cache_command(action, cache_path.clone())
        }
        Some(Command::Status { api_base }) => run_status(api_base),
        None => run_query(&cli),
    };

    match result {
        Ok(()) => ExitCode::from(exit::OK),
        Err(failure) => {
            eprintln!("chembl: {}", failure.message);
            for hint in &failure.hints {
                eprintln!("        {hint}");
            }
            ExitCode::from(failure.code)
        }
    }
}

struct Failure {
    message: String,
    hints: Vec<String>,
    code: u8,
}

impl Failure {
    fn new(message: impl Into<String>, code: u8) -> Self {
        Self {
            message: message.into(),
            hints: Vec::new(),
            code,
        }
    }

    fn with_hint(mut self, hint: impl Into<String>) -> Self {
        self.hints.push(hint.into());
        self
    }
}

impl From<CacheError> for Failure {
    fn from(error: CacheError) -> Self {
        Failure::new(error.to_string(), exit::FAILED)
    }
}

fn run_query(cli: &Cli) -> Result<(), Failure> {
    let Some(query) = cli.compound.query.as_deref() else {
        let mut command = Cli::command();
        let _ = command.print_help();
        println!();
        return Err(Failure::new("no compound given", exit::USAGE));
    };

    let options = cli
        .compound
        .to_run_options()
        .map_err(|message| Failure::new(message, exit::USAGE))?;

    // The cache, unless the user turned it off.
    let mut cache = if options.no_cache {
        None
    } else {
        let path: PathBuf = match cli.compound.cache_path.clone() {
            Some(path) => path,
            None => default_cache_path()?,
        };
        Some(Cache::open(&path)?)
    };

    // The client, unless the run is offline.
    let mut client = if options.offline {
        None
    } else {
        let config = ClientConfig {
            base_url: cli.compound.api_base.clone(),
            max_retries: cli.compound.max_retries,
            ..ClientConfig::new(user_agent())
        };
        Some(
            ChemblClient::new(config)
                .map_err(|error| Failure::new(error.to_string(), exit::USAGE))?,
        )
    };

    let quiet = cli.compound.quiet || cli.compound.json;
    let show_progress = !quiet && std::io::stderr().is_terminal();
    let progress = |message: &str| {
        if show_progress {
            eprintln!("… {message}");
        }
    };

    let report = run_compound(query, &options, client.as_mut(), cache.as_mut(), progress)
        .map_err(app_failure)?;

    let rendered = if cli.compound.json {
        json::render(&report).map_err(|error| Failure::new(error.to_string(), exit::FAILED))?
    } else {
        text::render(&report, &cli.compound.to_render_options())
    };

    let stdout = std::io::stdout();
    let mut handle = stdout.lock();
    if writeln!(handle, "{rendered}").is_err() {
        // A closed pipe (`| head`) is not a failure worth a message.
        return Ok(());
    }
    Ok(())
}

fn app_failure(error: AppError) -> Failure {
    match &error {
        AppError::CompoundNotFound(query) => Failure::new(
            format!("no compound in ChEMBL matches `{query}`"),
            exit::NOT_FOUND,
        )
        .with_hint("try the ChEMBL ID, e.g. chembl CHEMBL941")
        .with_hint("names are matched exactly against pref_name and synonyms"),
        AppError::OfflineMiss { .. } | AppError::OfflineNoActivities { .. } => {
            Failure::new(error.to_string(), exit::NO_CACHED_DATA)
                .with_hint("run once without --offline to fill the cache")
        }
        AppError::Api(api_error) if api_error.is_retryable() => {
            Failure::new(error.to_string(), exit::NETWORK)
                .with_hint("ChEMBL may be busy; try again shortly")
        }
        _ => Failure::new(error.to_string(), exit::FAILED),
    }
}

fn run_cache_command(action: &CacheAction, cache_path: Option<PathBuf>) -> Result<(), Failure> {
    let path = match cache_path {
        Some(path) => path,
        None => default_cache_path()?,
    };
    let cache = Cache::open(&path)?;

    match action {
        CacheAction::Status => {
            let stats = cache.stats()?;
            println!("Cache      {}", cache.path().display());
            println!(
                "Contents   {} compound(s) · {} activity record(s) · {} cached fetch(es)",
                stats.compounds, stats.activities, stats.fetches
            );
            match (stats.newest_fetch, stats.oldest_fetch) {
                (Some(newest), Some(oldest)) => {
                    println!(
                        "Age        newest {} ({}) · oldest {} ({})",
                        format_utc(newest),
                        format_age(now_unix() - newest),
                        format_utc(oldest),
                        format_age(now_unix() - oldest)
                    );
                }
                _ => println!("Age        nothing cached yet"),
            }

            let fetches = cache.list_fetches()?;
            if !fetches.is_empty() {
                println!();
                println!(
                    "{:<14}  {:<22}  {:>8}  {:>8}  {:<10}  FETCHED",
                    "MOLECULE", "MEASUREMENT TYPES", "RECORDS", "IN CHEMBL", "COMPLETE"
                );
                for (molecule, type_set, stamp) in fetches {
                    println!(
                        "{:<14}  {:<22}  {:>8}  {:>8}  {:<10}  {} ({})",
                        molecule,
                        type_set,
                        stamp.stored_records,
                        stamp
                            .total_count
                            .map(|t| t.to_string())
                            .unwrap_or_else(|| "?".to_string()),
                        if stamp.complete { "yes" } else { "truncated" },
                        format_utc(stamp.fetched_at),
                        format_age(stamp.age_seconds())
                    );
                }
            }
        }
        CacheAction::Clear => {
            let stats = cache.stats()?;
            cache.clear()?;
            println!(
                "Cleared {} compound(s) and {} activity record(s) from {}",
                stats.compounds,
                stats.activities,
                cache.path().display()
            );
        }
    }
    Ok(())
}

fn run_status(api_base: &str) -> Result<(), Failure> {
    let config = ClientConfig {
        base_url: api_base.to_string(),
        ..ClientConfig::new(user_agent())
    };
    let mut client =
        ChemblClient::new(config).map_err(|error| Failure::new(error.to_string(), exit::USAGE))?;
    let status = client.status().map_err(|error| {
        let code = if error.is_retryable() {
            exit::NETWORK
        } else {
            exit::FAILED
        };
        Failure::new(error.to_string(), code)
    })?;

    println!("Endpoint   {}", client.base_url());
    println!(
        "Status     {}",
        status.status.as_deref().unwrap_or("not reported")
    );
    println!(
        "Release    {} ({})",
        status.db_version.as_deref().unwrap_or("not reported"),
        status
            .release_date
            .as_deref()
            .unwrap_or("date not reported")
    );
    println!();
    println!("Licence    {LICENSE_NAME} <{LICENSE_URL}>");
    println!("Attribution {ATTRIBUTION_NOTE}");
    println!("Cite       {CITATION_PRIMARY}");
    println!("           {CITATION_DATABASE}");
    println!("           {CITATION_WEB_SERVICES}");
    Ok(())
}
