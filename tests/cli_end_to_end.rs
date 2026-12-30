//! End-to-end runs of the `chembl` binary against the fixture server, and
//! then offline from the cache it wrote.

#[path = "../crates/chembl_api/tests/support/mod.rs"]
mod support;

use std::path::Path;
use std::process::{Command, Output};

use support::{Reply, TestServer, fixture_activity_count};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_chembl"))
        .args(args)
        .output()
        .expect("the chembl binary runs")
}

fn stdout(output: &Output) -> String {
    String::from_utf8_lossy(&output.stdout).to_string()
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).to_string()
}

fn cache_arg(dir: &Path) -> String {
    dir.join("cache.sqlite3").display().to_string()
}

#[test]
fn text_output_then_an_offline_run_from_the_cache() {
    let server = TestServer::start_with_fixtures();
    let dir = tempfile::tempdir().expect("temp dir");
    let cache = cache_arg(dir.path());

    // ---- first run: online, fills the cache
    let online = run(&[
        "imatinib",
        "--api-base",
        &server.base_url(),
        "--cache-path",
        &cache,
        "--quiet",
    ]);
    assert!(
        online.status.success(),
        "online run failed: {}",
        stderr(&online)
    );
    let text = stdout(&online);

    assert!(text.contains("IMATINIB"), "{text}");
    assert!(text.contains("CHEMBL941"), "{text}");
    assert!(
        text.contains("ChEMBL_37"),
        "the release must be shown: {text}"
    );
    assert!(
        text.contains("ChEMBL web services (live)"),
        "provenance must be shown: {text}"
    );
    assert!(text.contains("CC BY-SA 3.0"), "licence missing: {text}");
    assert!(text.contains("MEDIAN"), "{text}");
    assert!(
        text.contains("not a measurement"),
        "a median must be labelled a summary: {text}"
    );
    assert!(
        text.contains("--activity-type") && text.contains("--organism"),
        "filters must be switchable and visible: {text}"
    );
    assert!(
        text.contains("Ki, Kd, IC50, EC50"),
        "the active measurement types must be stated: {text}"
    );

    let requests_online = server.request_count();
    assert!(requests_online > 0);
    assert!(
        server.requests().iter().all(|r| r
            .user_agent
            .as_deref()
            .is_some_and(|agent| agent.starts_with("chembl_terminal/"))),
        "the app must identify itself, not the library it uses"
    );

    // ---- second run: offline, same compound, no network at all
    let offline = run(&["imatinib", "--cache-path", &cache, "--offline", "--quiet"]);
    assert!(
        offline.status.success(),
        "offline run failed: {}",
        stderr(&offline)
    );
    let offline_text = stdout(&offline);
    assert!(
        offline_text.contains("local cache"),
        "an offline answer must say it came from the cache: {offline_text}"
    );
    assert!(offline_text.contains("CHEMBL941"), "{offline_text}");
    assert_eq!(
        server.request_count(),
        requests_online,
        "an offline run must not touch the network"
    );

    // The summary table is the same whether it came from the network or cache.
    let summary_line = |body: &str| -> String {
        body.lines()
            .filter(|line| line.contains("CHEMBL1862"))
            .map(|line| line.split_whitespace().collect::<Vec<_>>().join(" "))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(
        summary_line(&text),
        summary_line(&offline_text),
        "cached numbers must match the fetched ones"
    );
}

#[test]
fn json_output_is_machine_readable_and_self_describing() {
    let server = TestServer::start_with_fixtures();
    let dir = tempfile::tempdir().expect("temp dir");
    let cache = cache_arg(dir.path());

    let output = run(&[
        "CHEMBL941",
        "--json",
        "--api-base",
        &server.base_url(),
        "--cache-path",
        &cache,
    ]);
    assert!(output.status.success(), "{}", stderr(&output));

    let value: serde_json::Value =
        serde_json::from_str(&stdout(&output)).expect("stdout is valid JSON");

    assert_eq!(value["schema_version"], 1);
    assert_eq!(value["compound"]["chembl_id"], "CHEMBL941");
    assert_eq!(value["compound"]["pref_name"], "IMATINIB");
    assert_eq!(value["provenance"]["chembl_release"], "ChEMBL_37");
    assert_eq!(value["provenance"]["source"], "network");
    assert_eq!(
        value["attribution"]["license"], "CC BY-SA 3.0 Unported",
        "the licence must travel with the data"
    );
    assert!(
        value["attribution"]["citation_database"]
            .as_str()
            .unwrap_or_default()
            .contains("Nucleic Acids Res"),
        "a citation must travel with the data"
    );
    assert!(
        value["summary_semantics"]
            .as_str()
            .unwrap_or_default()
            .contains("never summarised"),
        "the JSON must say how to read its summaries"
    );
    assert_eq!(value["fetch"]["retrieved"], fixture_activity_count());

    let groups = value["analysis"]["groups"]
        .as_array()
        .expect("groups array");
    assert!(!groups.is_empty());
    for group in groups {
        // Each group names its own measurement type, assay type and units.
        assert!(group["key"]["standard_type"].is_string());
        assert!(group["key"]["assay_type"].is_string());
        assert!(group["key"]["target"]["chembl_id"].is_string());
        if let Some(summary) = group["summary"].as_object() {
            // n and spread are always beside the median.
            assert!(summary.contains_key("n"));
            assert!(summary.contains_key("q1") && summary.contains_key("q3"));
            assert!(summary.contains_key("min") && summary.contains_key("max"));
        }
        assert!(group["n_censored"].is_number());
        assert!(group["n_missing_value"].is_number());
    }

    // Filters are part of the payload, not hidden in the renderer.
    let filters = &value["analysis"]["filters"];
    assert_eq!(filters["censored"], "flag");
    assert_eq!(
        filters["activity_types"],
        serde_json::json!(["Ki", "Kd", "IC50", "EC50"])
    );
}

#[test]
fn an_unknown_compound_exits_with_a_distinct_code() {
    let server = TestServer::start_with_fixtures();
    let dir = tempfile::tempdir().expect("temp dir");
    let cache = cache_arg(dir.path());

    let output = run(&[
        "zzzznotacompound",
        "--api-base",
        &server.base_url(),
        "--cache-path",
        &cache,
    ]);
    assert_eq!(output.status.code(), Some(2), "{}", stderr(&output));
    assert!(
        stderr(&output).contains("no compound in ChEMBL matches"),
        "{}",
        stderr(&output)
    );
}

#[test]
fn an_offline_run_without_a_cache_refuses_rather_than_inventing() {
    let dir = tempfile::tempdir().expect("temp dir");
    let cache = cache_arg(dir.path());
    let output = run(&["imatinib", "--cache-path", &cache, "--offline"]);
    assert_eq!(output.status.code(), Some(3), "{}", stderr(&output));
    assert!(stderr(&output).contains("--offline"), "{}", stderr(&output));
}

#[test]
fn a_network_failure_falls_back_to_the_cache_and_says_so() {
    let dir = tempfile::tempdir().expect("temp dir");
    let cache = cache_arg(dir.path());

    let good = TestServer::start_with_fixtures();
    let first = run(&[
        "imatinib",
        "--api-base",
        &good.base_url(),
        "--cache-path",
        &cache,
        "--quiet",
    ]);
    assert!(first.status.success(), "{}", stderr(&first));

    // A server that only fails, with --refresh so the cache is not used first.
    let broken = TestServer::start(|_, _| Reply::status(503, r#"{"error":"down"}"#));
    let second = run(&[
        "imatinib",
        "--api-base",
        &broken.base_url(),
        "--cache-path",
        &cache,
        "--refresh",
        "--max-retries",
        "0",
        "--quiet",
    ]);
    assert!(second.status.success(), "{}", stderr(&second));
    let text = stdout(&second);
    assert!(
        text.contains("network request failed") || text.contains("could not be reached"),
        "a cached fallback must be disclosed: {text}"
    );
}

#[test]
fn filters_change_the_numbers_and_the_printed_filter_line() {
    let server = TestServer::start_with_fixtures();
    let dir = tempfile::tempdir().expect("temp dir");
    let cache = cache_arg(dir.path());

    let base = run(&[
        "CHEMBL941",
        "--api-base",
        &server.base_url(),
        "--cache-path",
        &cache,
        "--quiet",
    ]);
    assert!(base.status.success(), "{}", stderr(&base));

    let binding_only = run(&[
        "CHEMBL941",
        "--cache-path",
        &cache,
        "--offline",
        "--assay-type",
        "B",
        "--activity-type",
        "Ki",
        "--censored",
        "drop",
        "--quiet",
    ]);
    assert!(binding_only.status.success(), "{}", stderr(&binding_only));
    let text = stdout(&binding_only);
    assert!(text.contains("B (binding)"), "{text}");
    assert!(text.contains("dropped"), "{text}");
    assert!(
        !text.contains("  F  "),
        "functional assays must be gone: {text}"
    );
}

#[test]
fn cache_status_reports_what_is_stored() {
    let server = TestServer::start_with_fixtures();
    let dir = tempfile::tempdir().expect("temp dir");
    let cache = cache_arg(dir.path());

    let filled = run(&[
        "imatinib",
        "--api-base",
        &server.base_url(),
        "--cache-path",
        &cache,
        "--quiet",
    ]);
    assert!(filled.status.success(), "{}", stderr(&filled));

    let status = run(&["cache", "status", "--cache-path", &cache]);
    assert!(status.status.success(), "{}", stderr(&status));
    let text = stdout(&status);
    assert!(text.contains("CHEMBL941"), "{text}");
    assert!(text.contains("IC50"), "{text}");
    assert!(
        text.contains(&fixture_activity_count().to_string()),
        "{text}"
    );

    let cleared = run(&["cache", "clear", "--cache-path", &cache]);
    assert!(cleared.status.success(), "{}", stderr(&cleared));
    let after = run(&["cache", "status", "--cache-path", &cache]);
    assert!(
        stdout(&after).contains("nothing cached yet"),
        "{}",
        stdout(&after)
    );
}

#[test]
fn status_subcommand_prints_release_licence_and_citation() {
    let server = TestServer::start_with_fixtures();
    let output = run(&["status", "--api-base", &server.base_url()]);
    assert!(output.status.success(), "{}", stderr(&output));
    let text = stdout(&output);
    assert!(text.contains("ChEMBL_37"), "{text}");
    assert!(text.contains("CC BY-SA 3.0"), "{text}");
    assert!(text.contains("doi:10.1093/nar/gky1075"), "{text}");
    assert!(
        text.contains("release number is clearly displayed"),
        "{text}"
    );
}

#[test]
fn no_arguments_prints_help_and_a_usage_code() {
    let output = run(&[]);
    assert_eq!(output.status.code(), Some(64));
    assert!(stdout(&output).contains("Usage"), "{}", stdout(&output));
}

#[test]
fn the_interactive_explorer_refuses_to_run_without_a_terminal() {
    let output = run(&["tui", "imatinib", "--offline"]);
    assert_eq!(output.status.code(), Some(64), "{}", stderr(&output));
    assert!(output.stdout.is_empty());
    assert!(
        stderr(&output).contains("needs an interactive terminal"),
        "{}",
        stderr(&output)
    );
}
