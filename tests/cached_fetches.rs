//! Runs that follow one another over the same cache: what one run stores must
//! never make a later one wrong or incomplete.

#[path = "../crates/chembl_api/tests/support/mod.rs"]
mod support;

use std::path::Path;
use std::time::Duration;

use chembl_api::{ActivityQuery, ActivityRecord, ChemblClient, ClientConfig, Compound};
use chembl_terminal::analysis::Filters;
use chembl_terminal::app::{
    DataSource, Loaded, ProteinFetcher, RunOptions, add_assay_confidence, load_compound,
};
use chembl_terminal::cache::{Cache, type_set_key};
use chembl_terminal::uniprot::{UniprotClient, UniprotConfig};
use support::{Reply, TestServer, activity_as, filtering_reply, fixture};

const DEFAULT_TYPES: [&str; 4] = ["Ki", "Kd", "IC50", "EC50"];

fn serve(records: Vec<serde_json::Value>) -> TestServer {
    TestServer::start(move |target, _| filtering_reply(target, &records))
}

fn client(server: &TestServer) -> ChemblClient {
    ChemblClient::new(ClientConfig {
        base_url: server.base_url(),
        min_request_interval: Duration::from_millis(1),
        initial_backoff: Duration::from_millis(1),
        max_retries: 0,
        // Two records a page, so a small --max-records really cuts a walk short.
        page_size: 2,
        ..ClientConfig::new("chembl_terminal-tests")
    })
    .expect("client")
}

fn compound(chembl_id: &str, parent: Option<&str>) -> Compound {
    let mut compound = Compound::new(chembl_id);
    compound.parent_chembl_id = parent.map(str::to_string);
    compound
}

/// A cache file in a temporary directory that already knows the compounds.
fn cache(dir: &Path) -> Cache {
    let cache = Cache::open(&dir.join("cache.sqlite3")).expect("cache");
    for compound in [
        compound("CHEMBL941", Some("CHEMBL941")),
        compound("CHEMBL1642", Some("CHEMBL941")),
        compound("CHEMBL7022", None),
    ] {
        cache.put_compound(&compound, None).expect("compound");
    }
    cache
}

fn options(types: &[&str]) -> RunOptions {
    RunOptions {
        filters: Filters {
            activity_types: types.iter().map(|t| t.to_string()).collect(),
            ..Filters::default()
        },
        ..RunOptions::default()
    }
}

fn load(id: &str, options: &RunOptions, server: &TestServer, cache: &mut Cache) -> Loaded {
    load_compound(id, options, Some(&mut client(server)), Some(cache), |_| {}).expect("loaded")
}

fn ids(records: &[ActivityRecord]) -> Vec<i64> {
    records.iter().map(|r| r.activity_id).collect()
}

fn activity_requests(server: &TestServer) -> usize {
    server
        .requests()
        .iter()
        .filter(|r| r.target.contains("/activity.json"))
        .count()
}

/// One record per type, all measured on the parent.
fn one_of_each(types: &[&str]) -> Vec<serde_json::Value> {
    types
        .iter()
        .zip(1..)
        .map(|(kind, id)| activity_as(id, "CHEMBL941", Some("CHEMBL941"), kind))
        .collect()
}

#[test]
fn asking_for_other_types_in_between_does_not_lose_records() {
    let server = serve(one_of_each(&["Ki", "Kd", "IC50", "EC50", "Potency"]));
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());

    let first = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache);
    assert_eq!(ids(&first.records), [1, 2, 3, 4]);
    let between = load(
        "CHEMBL941",
        &options(&["IC50", "Potency"]),
        &server,
        &mut cache,
    );
    assert_eq!(ids(&between.records), [3, 5]);

    let again = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache);
    assert_eq!(
        ids(&again.records),
        [1, 2, 3, 4],
        "Ki, Kd and EC50 must not vanish"
    );
}

#[test]
fn the_cache_key_names_exactly_the_types_that_are_sent() {
    let server = serve(one_of_each(&["Ki"]));
    let query = ActivityQuery {
        standard_types: ["ki", " ratio ", "", "Ratio", "ec50", "pIC50"]
            .map(str::to_string)
            .to_vec(),
        max_records: 10,
    };
    client(&server)
        .activities("CHEMBL941", &query, |_, _| {})
        .expect("activities");
    let requests = server.requests();
    let sent = requests[0]
        .target
        .split('&')
        .find_map(|part| part.strip_prefix("standard_type__in="))
        .expect("a type filter");
    let mut sent: Vec<&str> = sent.split("%2C").collect();
    sent.sort_unstable();
    assert_eq!(sent.join(","), type_set_key(&query));
}

#[test]
fn a_miscased_type_is_sent_in_chembls_spelling() {
    let server = serve(one_of_each(&["Ki", "Potency"]));
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());

    let miscased = load(
        "CHEMBL941",
        &options(&["ki", "POTENCY"]),
        &server,
        &mut cache,
    );
    assert_eq!(ids(&miscased.records), [1, 2]);

    let before = activity_requests(&server);
    let spelled = load(
        "CHEMBL941",
        &options(&["Ki", "Potency"]),
        &server,
        &mut cache,
    );
    assert_eq!(ids(&spelled.records), [1, 2]);
    assert_eq!(activity_requests(&server), before, "it is the same request");
}

#[test]
fn an_empty_answer_to_a_typo_is_not_reused_for_the_right_spelling() {
    let server = serve(one_of_each(&["Residual activity"]));
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());

    let typo = load(
        "CHEMBL941",
        &options(&["residual activity"]),
        &server,
        &mut cache,
    );
    assert!(typo.records.is_empty(), "ChEMBL matches the case exactly");

    let right = load(
        "CHEMBL941",
        &options(&["Residual activity"]),
        &server,
        &mut cache,
    );
    assert_eq!(ids(&right.records), [1]);
}

#[test]
fn raising_max_records_after_a_truncated_fetch_asks_chembl_again() {
    let records: Vec<_> = (1..=5)
        .map(|id| activity_as(id, "CHEMBL941", Some("CHEMBL941"), "IC50"))
        .collect();
    let server = serve(records);
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    let limit = |max_records| RunOptions {
        max_records,
        ..options(&DEFAULT_TYPES)
    };

    let first = load("CHEMBL941", &limit(2), &server, &mut cache);
    assert_eq!(first.records.len(), 2);
    assert!(first.fetch.truncated);

    // The same limit or a lower one is answered by what is stored.
    let before = activity_requests(&server);
    for max_records in [2, 1] {
        let reused = load("CHEMBL941", &limit(max_records), &server, &mut cache);
        assert_eq!(reused.provenance.source, DataSource::Cache);
        assert_eq!(reused.records.len(), 2);
    }
    assert_eq!(activity_requests(&server), before);

    // Offline, the partial copy is all there is: used, and said to be partial.
    let offline = RunOptions {
        offline: true,
        ..limit(100)
    };
    let partial = load_compound("CHEMBL941", &offline, None, Some(&mut cache), |_| {})
        .expect("offline still works");
    assert_eq!(partial.records.len(), 2);
    assert!(partial.fetch.truncated);
    assert!(
        partial
            .warnings
            .iter()
            .any(|w| w.contains("Only the first 2 of 5")),
        "{:?}",
        partial.warnings
    );

    // So it is when ChEMBL cannot be reached.
    let broken = TestServer::start(|_, _| Reply::status(503, "{}"));
    let fallback = load("CHEMBL941", &limit(100), &broken, &mut cache);
    assert_eq!(
        fallback.provenance.source,
        DataSource::CacheAfterNetworkFailure
    );
    assert_eq!(fallback.records.len(), 2);
    assert!(fallback.fetch.truncated);

    let raised = load("CHEMBL941", &limit(100), &server, &mut cache);
    assert_eq!(ids(&raised.records), [1, 2, 3, 4, 5]);
    assert_eq!(raised.provenance.source, DataSource::Network);
    assert!(!raised.fetch.truncated);
}

/// Two records on imatinib itself and one on its mesylate salt.
fn parent_and_salt() -> Vec<serde_json::Value> {
    vec![
        activity_as(1, "CHEMBL941", Some("CHEMBL941"), "IC50"),
        activity_as(2, "CHEMBL1642", Some("CHEMBL941"), "IC50"),
        activity_as(3, "CHEMBL941", Some("CHEMBL941"), "IC50"),
    ]
}

#[test]
fn salt_records_are_included_and_keep_their_own_id_in_the_cache() {
    let server = serve(parent_and_salt());
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());

    let online = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache);
    let forms = |loaded: &Loaded| -> Vec<(i64, String)> {
        loaded
            .records
            .iter()
            .map(|r| (r.activity_id, r.molecule_chembl_id.clone()))
            .collect()
    };
    let expected = [
        (1, "CHEMBL941".to_string()),
        (2, "CHEMBL1642".to_string()),
        (3, "CHEMBL941".to_string()),
    ];
    assert_eq!(forms(&online), expected);

    let offline = RunOptions {
        offline: true,
        ..options(&DEFAULT_TYPES)
    };
    let cached = load_compound("CHEMBL941", &offline, None, Some(&mut cache), |_| {})
        .expect("offline answer");
    assert_eq!(forms(&cached), expected);

    // The forms are pooled, and that is said in both runs.
    let report = cached.clone().into_report(&Filters::default());
    assert_eq!(report.analysis.groups.len(), 1);
    assert_eq!(
        report.analysis.groups[0].summary.as_ref().map(|s| s.n),
        Some(3)
    );
    for loaded in [&online, &cached] {
        let text = loaded.warnings.join("\n");
        assert!(
            text.contains("1 of the 3 record(s)") && text.contains("CHEMBL1642 (1)"),
            "{text}"
        );
    }
}

#[test]
fn asking_for_a_salt_covers_every_form_and_does_not_claim_otherwise() {
    let server = serve(parent_and_salt());
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());

    let salt = load("CHEMBL1642", &options(&DEFAULT_TYPES), &server, &mut cache);
    assert_eq!(ids(&salt.records), [1, 2, 3]);
    let text = salt.warnings.join("\n");
    assert!(!text.contains("recorded against the parent"), "{text}");
    assert!(
        text.contains("2 of the 3 record(s)") && text.contains("CHEMBL941 (2)"),
        "{text}"
    );
}

#[test]
fn a_compound_without_a_parent_still_has_its_records() {
    let server = serve(vec![activity_as(1, "CHEMBL7022", None, "IC50")]);
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());

    let loaded = load("CHEMBL7022", &options(&DEFAULT_TYPES), &server, &mut cache);
    assert_eq!(ids(&loaded.records), [1]);
    assert!(loaded.warnings.is_empty(), "{:?}", loaded.warnings);
}

#[test]
fn a_wider_cached_fetch_is_mentioned_only_when_it_is_used() {
    let server = serve(one_of_each(&["Ki", "IC50"]));
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    let mentioned = |loaded: &Loaded| loaded.warnings.iter().any(|w| w.contains("wider fetch"));

    load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache);
    let reused = load("CHEMBL941", &options(&["Ki"]), &server, &mut cache);
    assert_eq!(reused.provenance.source, DataSource::Cache);
    assert!(mentioned(&reused), "{:?}", reused.warnings);

    let refresh = RunOptions {
        refresh: true,
        ..options(&["Ki"])
    };
    let broken = TestServer::start(|target, _| {
        if target.contains("/activity.json") {
            return Reply::status(503, "{}");
        }
        filtering_reply(target, &[])
    });
    let fallback = load("CHEMBL941", &refresh, &broken, &mut cache);
    assert_eq!(
        fallback.provenance.source,
        DataSource::CacheAfterNetworkFailure
    );
    assert!(mentioned(&fallback), "{:?}", fallback.warnings);

    let fetched = load("CHEMBL941", &refresh, &server, &mut cache);
    assert_eq!(fetched.provenance.source, DataSource::Network);
    assert!(!mentioned(&fetched), "{:?}", fetched.warnings);
}

#[test]
fn a_typo_finds_nothing_in_the_cache_either() {
    let server = serve(one_of_each(&["Ki", "Residual activity"]));
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    load("CHEMBL941", &options(&[]), &server, &mut cache);

    let mut kept = |kind: &str| {
        let options = options(&[kind]);
        let loaded = load("CHEMBL941", &options, &server, &mut cache);
        assert_eq!(loaded.provenance.source, DataSource::Cache);
        loaded.into_report(&options.filters).analysis.counts.kept
    };
    assert_eq!(kept("Residual activity"), 1);
    assert_eq!(kept("residual activity"), 0, "as ChEMBL itself answers");
    assert_eq!(kept("ki"), 1, "known types are corrected");
}

#[test]
fn compound_details_expire_like_the_records_do() {
    let server = serve(parent_and_salt());
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    let lookups = |server: &TestServer| {
        let requests = server.requests();
        requests
            .iter()
            .filter(|r| r.target.contains("/molecule"))
            .count()
    };
    let age_compounds = || {
        rusqlite::Connection::open(dir.path().join("cache.sqlite3"))
            .and_then(|db| db.execute("UPDATE compound SET fetched_at = 0", []))
            .expect("aged");
    };
    let options = options(&DEFAULT_TYPES);

    load("CHEMBL941", &options, &server, &mut cache);
    assert_eq!(lookups(&server), 0, "a fresh copy is used");

    age_compounds();
    let by_id = load("CHEMBL941", &options, &server, &mut cache);
    assert_eq!(lookups(&server), 1, "an old one is looked up again");
    assert_eq!(by_id.compound.pref_name.as_deref(), Some("IMATINIB"));

    // Found by its preferred name alone: no search for it was ever cached.
    age_compounds();
    let broken = TestServer::start(|_, _| Reply::status(503, "{}"));
    let fallback = load("imatinib", &options, &broken, &mut cache);
    assert_eq!(fallback.compound.chembl_id, "CHEMBL941");
    assert!(
        fallback.warnings.iter().any(|w| w.contains("reached")),
        "{:?}",
        fallback.warnings
    );
    load("imatinib", &options, &server, &mut cache);
    assert_eq!(lookups(&server), 2);

    age_compounds();
    let offline = RunOptions {
        offline: true,
        ..options
    };
    load_compound("imatinib", &offline, None, Some(&mut cache), |_| {})
        .expect("offline uses what there is");
}

#[test]
fn a_record_that_does_not_name_its_form_is_not_given_the_parent() {
    let mut unnamed = activity_as(1, "", Some("CHEMBL941"), "IC50");
    unnamed["molecule_chembl_id"] = serde_json::Value::Null;
    let server = serve(vec![unnamed]);
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());

    let loaded = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache);
    assert_eq!(loaded.records[0].molecule_chembl_id, "");
    let text = loaded.warnings.join("\n");
    assert!(text.contains("1 record(s) do not say which form"), "{text}");
    assert!(!text.contains("measured on other forms"), "{text}");
}

#[test]
fn fetches_of_different_types_stay_side_by_side() {
    let server = serve(one_of_each(&["Ki", "Kd", "IC50", "EC50", "Potency"]));
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache);
    load("CHEMBL941", &options(&["Potency"]), &server, &mut cache);

    let before = activity_requests(&server);
    let four = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache);
    assert_eq!(ids(&four.records), [1, 2, 3, 4]);
    let one = load("CHEMBL941", &options(&["Potency"]), &server, &mut cache);
    assert_eq!(ids(&one.records), [5], "each fetch has its own rows only");
    assert_eq!(
        activity_requests(&server),
        before,
        "both come from the cache"
    );
}

/// A server that knows three compounds called TWIN: two parents and a salt
/// with the lowest number of all.
fn twins() -> TestServer {
    let list: serde_json::Value =
        serde_json::from_str(&fixture("molecule_by_name_imatinib.json")).expect("fixture");
    let molecules: Vec<serde_json::Value> = [
        ("CHEMBL900", "CHEMBL900"),
        ("CHEMBL7", "CHEMBL900"),
        ("CHEMBL100", "CHEMBL100"),
    ]
    .iter()
    .map(|(id, parent)| {
        let mut molecule = list["molecules"][0].clone();
        molecule["molecule_chembl_id"] = serde_json::json!(id);
        molecule["pref_name"] = serde_json::json!("TWIN");
        molecule["molecule_hierarchy"]["parent_chembl_id"] = serde_json::json!(parent);
        molecule
    })
    .collect();
    let records = vec![activity_as(1, "CHEMBL100", Some("CHEMBL100"), "IC50")];
    TestServer::start(move |target, _| {
        if target.contains("/molecule.json") {
            let mut list = list.clone();
            list["molecules"] = serde_json::json!(molecules);
            return Reply::json(list.to_string());
        }
        for molecule in &molecules {
            let id = molecule["molecule_chembl_id"].as_str().unwrap_or_default();
            if target.contains(&format!("/molecule/{id}.json")) {
                return Reply::json(molecule.to_string());
            }
        }
        filtering_reply(target, &records)
    })
}

#[test]
fn a_name_with_several_compounds_is_warned_about_on_every_run() {
    let server = twins();
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = Cache::open(&dir.path().join("cache.sqlite3")).expect("cache");
    let options = options(&DEFAULT_TYPES);
    let check = |loaded: &Loaded, run: &str| {
        assert_eq!(loaded.compound.chembl_id, "CHEMBL100", "{run}");
        let mut others: Vec<&str> = loaded
            .other_matches
            .iter()
            .map(|c| c.chembl_id.as_str())
            .collect();
        others.sort_unstable();
        assert_eq!(others, ["CHEMBL7", "CHEMBL900"], "{run}");
        let warnings = loaded.warnings.join("\n");
        assert!(
            warnings.contains("matched 3 compounds in ChEMBL; showing CHEMBL100"),
            "{run}: {warnings}"
        );
    };

    check(&load("twin", &options, &server, &mut cache), "online");
    let before = server.request_count();
    check(&load("Twin", &options, &server, &mut cache), "cached");
    assert_eq!(server.request_count(), before, "nothing was asked again");

    let offline = RunOptions {
        offline: true,
        ..options.clone()
    };
    let loaded = load_compound("twin", &offline, None, Some(&mut cache), |_| {}).expect("offline");
    check(&loaded, "offline");

    let refresh = RunOptions {
        refresh: true,
        ..options
    };
    let broken = TestServer::start(|_, _| Reply::status(503, "{}"));
    check(
        &load("twin", &refresh, &broken, &mut cache),
        "after a network failure",
    );
}

#[test]
fn a_cached_name_that_fits_several_compounds_is_chosen_like_a_search() {
    // Each was looked up by ID, so no search was ever stored.
    let server = twins();
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = Cache::open(&dir.path().join("cache.sqlite3")).expect("cache");
    let options = options(&DEFAULT_TYPES);
    for id in ["CHEMBL7", "CHEMBL900", "CHEMBL100"] {
        load(id, &options, &server, &mut cache);
    }
    let offline = RunOptions {
        offline: true,
        ..options
    };
    let loaded = load_compound("twin", &offline, None, Some(&mut cache), |_| {}).expect("offline");
    assert_eq!(
        loaded.compound.chembl_id, "CHEMBL100",
        "a parent before a salt, then the lowest number"
    );
    let warnings = loaded.warnings.join("\n");
    assert!(
        warnings.contains("matched 3 compounds in the cache; showing CHEMBL100"),
        "{warnings}"
    );
}

#[test]
fn a_cached_name_does_not_stand_in_for_a_search_online() {
    // Only the salt is cached, and nothing says others share its name.
    let server = twins();
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = Cache::open(&dir.path().join("cache.sqlite3")).expect("cache");
    let options = options(&DEFAULT_TYPES);
    load("CHEMBL7", &options, &server, &mut cache);

    // Offline, or when ChEMBL cannot be reached, it is all there is.
    let offline = RunOptions {
        offline: true,
        ..options.clone()
    };
    let loaded = load_compound("twin", &offline, None, Some(&mut cache), |_| {}).expect("offline");
    assert_eq!(loaded.compound.chembl_id, "CHEMBL7");
    let broken = TestServer::start(|_, _| Reply::status(503, "{}"));
    let loaded = load("twin", &options, &broken, &mut cache);
    assert_eq!(loaded.compound.chembl_id, "CHEMBL7");
    assert!(loaded.warnings.iter().any(|w| w.contains("reached")));

    let loaded = load("twin", &options, &server, &mut cache);
    assert_eq!(loaded.compound.chembl_id, "CHEMBL100", "ChEMBL was asked");
    let warnings = loaded.warnings.join("\n");
    assert!(warnings.contains("matched 3 compounds"), "{warnings}");
}

/// Make every insert into `table` fail, as a full disk would.
fn break_writes(dir: &Path, table: &str) {
    rusqlite::Connection::open(dir.join("cache.sqlite3"))
        .and_then(|db| {
            db.execute_batch(&format!(
                "CREATE TRIGGER broken_{table} BEFORE INSERT ON {table}
                 BEGIN SELECT RAISE(FAIL, 'disk is full'); END;"
            ))
        })
        .expect("trigger");
}

#[test]
fn a_failed_cache_write_is_a_warning_not_a_lost_result() {
    for table in ["compound", "compound_alias", "activity", "activity_fetch"] {
        let server = TestServer::start_with_fixtures();
        let dir = tempfile::tempdir().expect("temp dir");
        let mut cache = Cache::open(&dir.path().join("cache.sqlite3")).expect("cache");
        break_writes(dir.path(), table);
        for query in ["imatinib", "CHEMBL941"] {
            let refresh = RunOptions {
                refresh: true,
                ..options(&DEFAULT_TYPES)
            };
            let loaded = load(query, &refresh, &server, &mut cache);
            assert_eq!(loaded.records.len(), 300, "{table}");
            assert_eq!(loaded.provenance.source, DataSource::Network);
            let warned = loaded
                .warnings
                .iter()
                .any(|w| w.contains("could not be saved") && w.contains("disk is full"));
            // Looking up an ID stores no search term.
            let expected = !(table == "compound_alias" && query == "CHEMBL941");
            assert_eq!(warned, expected, "{table}, {query}: {:?}", loaded.warnings);
        }
        assert_eq!(cache.stats().expect("stats").fetches > 0, {
            table.starts_with("compound")
        });
    }
}

#[test]
fn a_failed_protein_write_is_a_warning_not_a_lost_result() {
    for table in ["target_detail", "target_protein", "protein"] {
        let server = TestServer::start_with_fixtures();
        let body = std::fs::read_to_string(
            Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/uniprot_P00519_P11274.json"),
        )
        .expect("fixture");
        let uniprot_server = TestServer::start(move |_, _| Reply::json(body.clone()));
        let uniprot = UniprotClient::new(UniprotConfig {
            base_url: uniprot_server.base_url(),
            ..UniprotConfig::new("chembl_terminal-tests")
        })
        .expect("client");
        let dir = tempfile::tempdir().expect("temp dir");
        let cache = Cache::open(&dir.path().join("cache.sqlite3")).expect("cache");
        break_writes(dir.path(), table);
        let mut fetcher = ProteinFetcher::new(
            Some(client(&server)),
            Some(uniprot),
            Some(cache),
            Duration::from_secs(60),
        );
        let info = fetcher.load("CHEMBL1862", &[]).expect("the protein");
        assert_eq!(info.proteins.len(), 1, "{table}");
        assert!(
            info.warnings
                .iter()
                .any(|w| w.contains("could not be saved") && w.contains("disk is full")),
            "{table}: {:?}",
            info.warnings
        );
    }
}

#[test]
fn target_types_are_fetched_once_and_then_read_from_the_cache() {
    let server = serve(one_of_each(&["Ki", "IC50"]));
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());

    let target_requests = |server: &TestServer| -> Vec<String> {
        server
            .requests()
            .iter()
            .filter(|r| r.target.contains("/target.json"))
            .map(|r| r.target.clone())
            .collect()
    };

    let first = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache);
    let asked = target_requests(&server);
    assert_eq!(asked.len(), 1, "one batch for every target: {asked:?}");
    assert!(
        asked[0].contains("only=target_chembl_id%2Cpref_name%2Corganism%2Ctarget_type"),
        "{asked:?}"
    );
    assert_eq!(first.target_kinds.len(), 1, "the fixture has one target");
    assert_eq!(
        first
            .into_report(&Filters::default())
            .analysis
            .groups
            .iter()
            .map(|group| group.target_kind.label())
            .collect::<Vec<&str>>(),
        // What ChEMBL really calls CHEMBL2111414, the fixture's target.
        ["protein family", "protein family"]
    );

    let again = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache);
    assert_eq!(
        target_requests(&server).len(),
        1,
        "the second run asks ChEMBL nothing about the targets"
    );
    assert_eq!(again.target_kinds.len(), 1);

    // A types-only row must not stand in for the protein screen's own fetch,
    // which needs the target's components.
    let body = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/uniprot_P00519_P11274.json"),
    )
    .expect("fixture");
    let uniprot_server = TestServer::start(move |_, _| Reply::json(body.clone()));
    let uniprot = UniprotClient::new(UniprotConfig {
        base_url: uniprot_server.base_url(),
        ..UniprotConfig::new("chembl_terminal-tests")
    })
    .expect("client");
    let fixtures = TestServer::start_with_fixtures();
    let mut fetcher = ProteinFetcher::new(
        Some(client(&fixtures)),
        Some(uniprot),
        Some(Cache::open(&dir.path().join("cache.sqlite3")).expect("cache")),
        Duration::from_secs(86_400),
    );
    let info = fetcher.load("CHEMBL1862", &[]).expect("the protein screen");
    assert_eq!(
        info.proteins.len(),
        1,
        "the components are fetched, not assumed absent"
    );
}

#[test]
fn offline_leaves_the_target_type_unknown_and_says_so() {
    let server = serve(one_of_each(&["Ki"]));

    // A fresh cache, so nothing is known about the targets.
    let records = {
        let empty = tempfile::tempdir().expect("temp dir");
        let mut cold = cache(empty.path());
        load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cold).records
    };
    assert_eq!(records.len(), 1);

    let offline = RunOptions {
        offline: true,
        ..options(&DEFAULT_TYPES)
    };
    let empty = tempfile::tempdir().expect("temp dir");
    let mut without_types = cache(empty.path());
    without_types
        .put_activities(
            "CHEMBL941",
            &ActivityQuery {
                standard_types: DEFAULT_TYPES.iter().map(|t| t.to_string()).collect(),
                max_records: 5_000,
            },
            &records,
            None,
            true,
            None,
        )
        .expect("activities");

    let loaded = load_compound(
        "CHEMBL941",
        &offline,
        None,
        Some(&mut without_types),
        |_| {},
    )
    .expect("offline run");
    assert!(loaded.target_kinds.is_empty());
    let warning = loaded
        .warnings
        .iter()
        .find(|warning| warning.contains("target type"))
        .expect("a warning naming the unknown types");
    assert!(warning.contains("offline"), "{warning}");

    let report = loaded.into_report(&Filters::default());
    assert!(
        report
            .analysis
            .groups
            .iter()
            .all(|group| group.target_kind.label() == "type unknown")
    );
}

#[test]
fn assay_confidence_is_asked_for_once_and_can_hide_the_weakest_rows() {
    let server = serve(one_of_each(&["Ki"]));
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    let loaded = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache);
    let mut report = loaded.into_report(&Filters::default());
    assert_eq!(report.analysis.groups.len(), 1);
    assert!(
        report.analysis.groups[0].confidence.is_none(),
        "off by default"
    );

    add_assay_confidence(
        &mut report,
        25,
        None,
        Some(&mut client(&server)),
        Some(&mut cache),
        |_| {},
    );
    assert_eq!(assay_requests(&server), 1);
    let confidence = report.analysis.groups[0]
        .confidence
        .as_ref()
        .expect("a score");
    assert_eq!(confidence.lowest, Some(4), "the saved assay's own score");
    assert_eq!(confidence.n_unknown, 0);

    // Cached: a second run asks nothing, and a minimum above the score hides
    // the row and says so.
    let mut again = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache)
        .into_report(&Filters::default());
    add_assay_confidence(
        &mut again,
        25,
        Some(5),
        Some(&mut client(&server)),
        Some(&mut cache),
        |_| {},
    );
    assert_eq!(assay_requests(&server), 1, "the score was cached");
    assert!(again.analysis.groups.is_empty());
    assert!(
        again
            .analysis
            .notes
            .iter()
            .any(|note| note.contains("--assay-confidence")),
        "{:?}",
        again.analysis.notes
    );
}

/// One record per target, each with an assay of its own, so a section holds
/// several rows that can be scored differently.
fn rows_with_assays(targets: &[&str]) -> Vec<serde_json::Value> {
    targets
        .iter()
        .zip(1..)
        .map(|(target, id)| {
            let mut record = activity_as(id, "CHEMBL941", Some("CHEMBL941"), "Ki");
            record["target_chembl_id"] = serde_json::json!(target);
            record["target_pref_name"] = serde_json::json!(format!("Target {target}"));
            record["assay_chembl_id"] = serde_json::json!(format!("CHEMBL90000{id}"));
            record
        })
        .collect()
}

/// A server that answers assay lookups with the scores given, by position.
/// `None` is an assay ChEMBL holds but gives no confidence score for.
fn serve_scored(records: Vec<serde_json::Value>, scores: Vec<Option<i64>>) -> TestServer {
    TestServer::start(move |target, _| {
        let (path, query) = target.split_once('?').unwrap_or((target, ""));
        if !path.ends_with("/assay.json") {
            return filtering_reply(target, &records);
        }
        let asked: Vec<String> = query
            .split('&')
            .find_map(|part| part.strip_prefix("assay_chembl_id__in="))
            .map(|ids| ids.split("%2C").map(str::to_string).collect())
            .unwrap_or_default();
        let assays: Vec<serde_json::Value> = scores
            .iter()
            .zip(1..)
            .map(|(score, id)| (format!("CHEMBL90000{id}"), score))
            .filter(|(id, _)| asked.contains(id))
            .map(|(id, score)| {
                serde_json::json!({
                    "assay_chembl_id": id,
                    "confidence_score": score,
                    "confidence_description": score.map(|_| "Homologous single protein target assigned"),
                    "bao_label": "single protein format",
                })
            })
            .collect();
        Reply::json(
            serde_json::json!({
                "page_meta": { "limit": 200, "offset": 0, "previous": null, "next": null,
                               "total_count": assays.len() },
                "assays": assays,
            })
            .to_string(),
        )
    })
}

fn assay_requests(server: &TestServer) -> usize {
    server
        .requests()
        .iter()
        .filter(|r| r.target.contains("/assay.json"))
        .count()
}

/// Four rows, two of them weak: a run with a minimum must show the two that
/// pass, not fill the gap with rows it never looked up.
#[test]
fn a_minimum_confidence_never_shows_a_row_it_did_not_score() {
    let targets = ["CHEMBL8001", "CHEMBL8002", "CHEMBL8003", "CHEMBL8004"];
    let server = serve_scored(
        rows_with_assays(&targets),
        vec![Some(9), Some(1), Some(1), Some(8)],
    );
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    let mut report = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache)
        .into_report(&Filters::default());
    assert_eq!(report.analysis.groups.len(), 4);
    let section = report.analysis.groups[0].section;
    assert!(
        report.analysis.groups.iter().all(|g| g.section == section),
        "the four rows share a section"
    );

    add_assay_confidence(
        &mut report,
        2,
        Some(7),
        Some(&mut client(&server)),
        Some(&mut cache),
        |_| {},
    );

    let shown: Vec<&str> = report
        .analysis
        .groups
        .iter()
        .take(2)
        .map(|group| group.key.target.chembl_id.as_str())
        .collect();
    assert_eq!(shown, ["CHEMBL8001", "CHEMBL8004"], "the 9 and the 8");
    for group in report.analysis.groups.iter().take(2) {
        let confidence = group.confidence.as_ref().expect("a resolved score");
        assert!(
            confidence.lowest.is_some_and(|lowest| lowest >= 7),
            "no row is shown without a score of 7 or more: {confidence:?}"
        );
    }
    assert!(
        report
            .analysis
            .notes
            .iter()
            .any(|note| note.starts_with("2 row(s) are hidden")),
        "{:?}",
        report.analysis.notes
    );
    // The per-section count the notes gave is restated, not left to
    // disagree with the table.
    assert!(
        report
            .analysis
            .notes
            .iter()
            .any(|note| note.starts_with("2 row(s) under")),
        "{:?}",
        report.analysis.notes
    );
}

/// A section is tested only until the table is full, so the JSON holds rows
/// nobody tested. It has to say so, and how many.
#[test]
fn the_report_says_how_far_a_minimum_was_tested() {
    let targets: Vec<String> = (1..=40).map(|n| format!("CHEMBL80{n:02}")).collect();
    let names: Vec<&str> = targets.iter().map(String::as_str).collect();
    // Row 1 is weak, row 2 passes, row 3 has no score; the rest are weak, and
    // past the point where the table is full.
    let mut scores = vec![Some(1); 40];
    scores[1] = Some(9);
    scores[2] = None;
    let server = serve_scored(rows_with_assays(&names), scores);
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    let mut report = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache)
        .into_report(&Filters::default());
    let section = report.analysis.groups[0].section;
    assert!(report.confidence_filter.is_none(), "no filter yet");

    add_assay_confidence(
        &mut report,
        2,
        Some(7),
        Some(&mut client(&server)),
        Some(&mut cache),
        |_| {},
    );

    let filter = report.confidence_filter.as_ref().expect("a filter ran");
    assert_eq!((filter.minimum, filter.rows_scanned_cap), (7, 200));
    assert_eq!(filter.sections.len(), 1);
    let counts = &filter.sections[0];
    assert_eq!(counts.section, section);
    assert_eq!(counts.n_rows, 40);
    assert_eq!(counts.n_tested, 3, "until two rows passed");
    assert_eq!(counts.n_passed, 2);
    assert_eq!(counts.n_passed_without_score, 1);
    assert_eq!(counts.n_kept, 39, "only the weak tested row went");

    // The same numbers can be read off the rows themselves.
    let groups = &report.analysis.groups;
    assert_eq!(groups.len(), counts.n_kept);
    let tested = groups.iter().filter(|g| g.confidence.is_some()).count();
    assert_eq!(tested, counts.n_passed, "every other row is untested");

    let json = chembl_terminal::ui::json::render(&report, false).expect("json");
    let json: serde_json::Value = serde_json::from_str(&json).expect("valid JSON");
    assert_eq!(json["confidence_filter"]["minimum"], 7);
    assert_eq!(json["confidence_filter"]["sections"][0]["n_tested"], 3);
}

/// A score ChEMBL does not give is not a low score.
#[test]
fn rows_chembl_scores_for_none_are_kept_and_reported_as_unknown() {
    let server = serve_scored(
        rows_with_assays(&["CHEMBL8001", "CHEMBL8002"]),
        vec![None, None],
    );
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    let mut report = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache)
        .into_report(&Filters::default());

    add_assay_confidence(
        &mut report,
        2,
        Some(7),
        Some(&mut client(&server)),
        Some(&mut cache),
        |_| {},
    );

    assert_eq!(report.analysis.groups.len(), 2, "nothing is hidden");
    for group in &report.analysis.groups {
        let confidence = group.confidence.as_ref().expect("a lookup");
        assert_eq!(confidence.lowest, None);
        assert_eq!(confidence.n_unknown, 1, "looked up, and ChEMBL gives none");
    }
    let notes = report.analysis.notes.join("\n");
    assert!(notes.contains("show '?' in CONF"), "{notes}");
    assert!(!notes.contains("could not be looked up"), "{notes}");
    assert!(!notes.contains("are hidden"), "{notes}");
}

/// Without a minimum the flag still costs one lookup for the whole table.
#[test]
fn asking_without_a_minimum_scores_only_the_rows_on_show() {
    let targets = ["CHEMBL8001", "CHEMBL8002", "CHEMBL8003", "CHEMBL8004"];
    let server = serve_scored(
        rows_with_assays(&targets),
        vec![Some(9), Some(1), Some(1), Some(8)],
    );
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    let mut report = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache)
        .into_report(&Filters::default());

    add_assay_confidence(
        &mut report,
        2,
        None,
        Some(&mut client(&server)),
        Some(&mut cache),
        |_| {},
    );

    assert_eq!(
        assay_requests(&server),
        1,
        "one request for the whole table"
    );
    assert_eq!(report.analysis.groups.len(), 4, "nothing is hidden");
    let scored = report
        .analysis
        .groups
        .iter()
        .filter(|group| group.confidence.is_some())
        .count();
    assert_eq!(scored, 2, "only the rows on show");
    assert!(report.confidence_filter.is_none(), "nothing was filtered");
}

/// A section where almost nothing reaches the minimum is not scanned to its
/// end: scoring stops, and the rows it never asked about are not shown, so
/// no row appears without a score.
#[test]
fn a_section_that_stops_short_shows_no_unscored_row() {
    let targets: Vec<String> = (1..=210).map(|n| format!("CHEMBL8{n:04}")).collect();
    let names: Vec<&str> = targets.iter().map(String::as_str).collect();
    let server = serve_scored(rows_with_assays(&names), vec![Some(1); 210]);
    let dir = tempfile::tempdir().expect("temp dir");
    let mut cache = cache(dir.path());
    let mut report = load(
        "CHEMBL941",
        &RunOptions {
            max_records: 500,
            ..options(&DEFAULT_TYPES)
        },
        &server,
        &mut cache,
    )
    .into_report(&Filters::default());
    assert_eq!(report.analysis.groups.len(), 210);

    add_assay_confidence(
        &mut report,
        3,
        Some(7),
        Some(&mut client(&server)),
        Some(&mut cache),
        |_| {},
    );

    assert!(
        report.analysis.groups.is_empty(),
        "nothing passes, and no unscored row stands in"
    );
    let notes = report.analysis.notes.join("\n");
    assert!(notes.contains("200 row(s) are hidden"), "{notes}");
    assert!(
        notes.contains("10 further row(s)") && notes.contains("were not scored"),
        "{notes}"
    );
    let filter = report.confidence_filter.as_ref().expect("a filter ran");
    let counts = &filter.sections[0];
    assert_eq!(
        (
            counts.n_rows,
            counts.n_tested,
            counts.n_passed,
            counts.n_kept
        ),
        (210, 200, 0, 0)
    );
    // Scoring stopped at the cap rather than asking about every row.
    assert!(
        assay_requests(&server) <= 14,
        "{} assay requests",
        assay_requests(&server)
    );
}

/// "ChEMBL gives no score" is a statement about ChEMBL. It must not be made
/// when ChEMBL was never asked, or did not answer.
#[test]
fn a_lookup_that_never_happened_is_not_reported_as_no_score() {
    let records = rows_with_assays(&["CHEMBL8001", "CHEMBL8002"]);
    let server = TestServer::start(move |target, _| {
        if target.contains("/assay.json") {
            return Reply::status(500, "{}");
        }
        filtering_reply(target, &records)
    });
    for (case, offline) in [("offline", true), ("failed request", false)] {
        for minimum in [None, Some(7)] {
            let dir = tempfile::tempdir().expect("temp dir");
            let mut cache = cache(dir.path());
            let mut report = load("CHEMBL941", &options(&DEFAULT_TYPES), &server, &mut cache)
                .into_report(&Filters::default());
            let mut online = client(&server);
            add_assay_confidence(
                &mut report,
                2,
                minimum,
                (!offline).then_some(&mut online),
                Some(&mut cache),
                |_| {},
            );

            assert_eq!(report.analysis.groups.len(), 2, "{case}: nothing is hidden");
            let notes = report.analysis.notes.join("\n");
            assert!(
                !notes.contains("ChEMBL gives no confidence score"),
                "{case}: {notes}"
            );
            assert!(
                notes.contains("2 row(s) have assays whose confidence could not be looked up"),
                "{case}: {notes}"
            );
            assert!(
                report
                    .warnings
                    .iter()
                    .any(|w| w.contains("assay confidence")),
                "{case}: {:?}",
                report.warnings
            );
        }
    }
}
