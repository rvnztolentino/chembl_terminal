//! Client behaviour against a loopback server replaying the fixtures:
//! politeness, paging, retries and error mapping.

mod support;

use std::sync::{Arc, Mutex};
use std::time::Duration;

use chembl_api::{ActivityQuery, ApiError, ChemblClient, ClientConfig};
use support::{
    Reply, SeenRequest, TestServer, activity_as, activity_page, filtering_reply, fixture,
    fixture_activity_count, fixture_reply, numbered_activities, query_number,
};

fn fast_client(base_url: String) -> ChemblClient {
    ChemblClient::new(ClientConfig {
        base_url,
        min_request_interval: Duration::from_millis(1),
        initial_backoff: Duration::from_millis(5),
        max_backoff: Duration::from_millis(20),
        request_timeout: Duration::from_secs(10),
        ..ClientConfig::new("chembl_api-tests")
    })
    .expect("client")
}

fn query() -> ActivityQuery {
    ActivityQuery {
        standard_types: vec!["Ki".into(), "Kd".into(), "IC50".into(), "EC50".into()],
        max_records: 5_000,
    }
}

#[test]
fn requests_ask_for_json() {
    let server = TestServer::start_with_fixtures();
    let mut client = fast_client(server.base_url());

    let status = client.status().expect("status");
    assert_eq!(status.db_version.as_deref(), Some("ChEMBL_37"));

    let seen = server.requests();
    assert_eq!(seen.len(), 1);
    assert_eq!(seen[0].accept.as_deref(), Some("application/json"));
}

#[test]
fn a_caller_identifies_itself_with_its_own_user_agent() {
    let server = TestServer::start_with_fixtures();
    let agent = "my_app/1.0 (+https://example.org/my_app)";
    let mut client = ChemblClient::new(ClientConfig {
        base_url: server.base_url(),
        ..ClientConfig::new(agent)
    })
    .expect("client");
    client.status().expect("status");

    assert_eq!(server.requests()[0].user_agent.as_deref(), Some(agent));
}

#[test]
fn only_the_fields_that_are_used_are_requested() {
    let server = TestServer::start_with_fixtures();
    let mut client = fast_client(server.base_url());
    let _ = client
        .molecule_by_id("CHEMBL941")
        .expect("molecule")
        .expect("found");

    let target = &server.requests()[0].target;
    assert!(
        target.contains("only="),
        "field selection missing: {target}"
    );
    assert!(
        target.contains("molecule_chembl_id")
            && target.contains("molecule_properties")
            && target.contains("molecule_structures"),
        "{target}"
    );
}

#[test]
fn measurement_types_reach_chembl_in_its_own_spelling() {
    // ChEMBL matches `standard_type` case sensitively: `KI` returns nothing
    // where `Ki` returns hundreds of records, so the filter must not be
    // upper-cased on its way out.
    let server = TestServer::start_with_fixtures();
    let mut client = fast_client(server.base_url());
    let _ = client
        .activities("CHEMBL941", &query(), |_, _| {})
        .expect("activities");

    let target = server
        .requests()
        .into_iter()
        .map(|r| r.target)
        .find(|t| t.contains("/activity.json"))
        .expect("an activity request");
    assert!(
        target.contains("standard_type__in=Ki%2CKd%2CIC50%2CEC50"),
        "{target}"
    );
    assert!(!target.contains("KI%2CKD"), "{target}");
}

#[test]
fn one_complete_page_is_fetched_once() {
    let server = TestServer::start_with_fixtures();
    let mut client = fast_client(server.base_url());

    let fetched = client
        .activities("CHEMBL941", &query(), |_, _| {})
        .expect("activities");

    assert_eq!(fetched.records.len(), fixture_activity_count());
    assert_eq!(fetched.total_count, Some(fixture_activity_count() as i64));
    assert!(!fetched.truncated);
    assert_eq!(fetched.skipped_total(), 0);

    let targets: Vec<String> = server
        .requests()
        .into_iter()
        .map(|r| r.target)
        .filter(|t| t.contains("/activity.json"))
        .collect();
    assert_eq!(
        targets.len(),
        1,
        "a complete first page needs no second request: {targets:?}"
    );
    assert!(targets[0].contains("offset=0"), "{:?}", targets[0]);
    assert!(
        targets[0].contains("order_by=activity_id"),
        "paging must be ordered to be stable: {:?}",
        targets[0]
    );
    assert!(targets[0].contains("limit=1000"), "{:?}", targets[0]);
}

#[test]
fn paging_walks_every_page_and_de_duplicates() {
    // Serve the fixture in pages of 120, with an overlapping record between
    // pages, as a shifting result set would produce.
    const PAGE: usize = 120;
    let server = TestServer::start(|target, _| {
        if !target.contains("/activity.json") {
            return fixture_reply(target);
        }
        let offset: usize = target
            .split('&')
            .find_map(|part| part.strip_prefix("offset="))
            .and_then(|value| value.parse().ok())
            .unwrap_or(0);
        let mut page: serde_json::Value =
            serde_json::from_str(&fixture("activity_CHEMBL941_page.json")).expect("fixture");
        let all = page["activities"].as_array().cloned().unwrap_or_default();
        let total = all.len();
        let start = offset
            .saturating_sub(if offset == 0 { 0 } else { 1 })
            .min(total);
        let end = (start + PAGE).min(total);
        page["activities"] = serde_json::Value::Array(all[start..end].to_vec());
        page["page_meta"] = serde_json::json!({
            "limit": PAGE,
            "offset": offset,
            "previous": serde_json::Value::Null,
            "next": if end < total { serde_json::json!("next") } else { serde_json::Value::Null },
            "total_count": total,
        });
        Reply::json(serde_json::to_string(&page).expect("page"))
    });
    let mut client = fast_client(server.base_url());

    let fetched = client
        .activities("CHEMBL941", &query(), |_, _| {})
        .expect("activities");

    let mut ids: Vec<i64> = fetched.records.iter().map(|r| r.activity_id).collect();
    let before = ids.len();
    ids.sort_unstable();
    ids.dedup();
    assert_eq!(
        before,
        ids.len(),
        "a repeated row must not be counted twice"
    );
    assert_eq!(fetched.records.len(), fixture_activity_count());

    let pages = server
        .requests()
        .into_iter()
        .filter(|r| r.target.contains("/activity.json"))
        .count();
    assert!(pages >= 3, "the walk must follow every page, saw {pages}");
}

#[test]
fn a_miscased_known_type_reaches_chembl_in_its_own_spelling() {
    let server = TestServer::start_with_fixtures();
    let mut client = fast_client(server.base_url());
    let query = ActivityQuery {
        standard_types: vec!["ki".into(), "ratio".into()],
        max_records: 5_000,
    };
    client
        .activities("CHEMBL941", &query, |_, _| {})
        .expect("activities");
    let target = &server.requests()[0].target;
    assert!(
        target.contains("standard_type__in=Ki%2Cratio&"),
        "known types are corrected, others sent as typed: {target}"
    );
}

#[test]
fn every_form_of_a_compound_is_fetched_and_keeps_its_own_id() {
    let records = vec![
        activity_as(1, "CHEMBL941", Some("CHEMBL941"), "IC50"),
        activity_as(2, "CHEMBL1642", Some("CHEMBL941"), "IC50"),
    ];
    let server = TestServer::start(move |target, _| filtering_reply(target, &records));
    let mut client = fast_client(server.base_url());
    let mut forms = |id: &str| -> Vec<String> {
        client
            .activities(id, &query(), |_, _| {})
            .expect("activities")
            .records
            .into_iter()
            .map(|r| r.molecule_chembl_id)
            .collect()
    };
    assert_eq!(forms("CHEMBL941"), ["CHEMBL941", "CHEMBL1642"]);
    // A salt is nobody's parent: its own records are still found.
    assert_eq!(forms("CHEMBL1642"), ["CHEMBL1642"]);
}

#[test]
fn records_without_a_parent_are_still_found_and_paged() {
    let records: Vec<_> = (1..=5)
        .map(|id| activity_as(id, "CHEMBL7022", None, "IC50"))
        .collect();
    let server = TestServer::start(move |target, _| filtering_reply(target, &records));
    let mut client = ChemblClient::new(ClientConfig {
        base_url: server.base_url(),
        min_request_interval: Duration::from_millis(1),
        page_size: 2,
        ..ClientConfig::new("chembl_api-tests")
    })
    .expect("client");
    let fetched = client
        .activities("CHEMBL7022", &query(), |_, _| {})
        .expect("activities");
    assert_eq!(fetched.records.len(), 5);
    assert_eq!(fetched.total_count, Some(5));
    assert!(!fetched.truncated);
}

#[test]
fn max_records_stops_the_walk_and_says_the_data_is_partial() {
    let server = TestServer::start(|target, _| {
        if target.contains("/activity.json") {
            let offset: usize = target
                .split('&')
                .find_map(|part| part.strip_prefix("offset="))
                .and_then(|value| value.parse().ok())
                .unwrap_or(0);
            // Always report a large total, so the walk is genuinely cut short.
            let mut page: serde_json::Value =
                serde_json::from_str(&activity_page(offset)).expect("page");
            page["page_meta"]["total_count"] = serde_json::json!(10_000);
            return Reply::json(serde_json::to_string(&page).expect("page"));
        }
        fixture_reply(target)
    });
    let mut client = fast_client(server.base_url());

    let fetched = client
        .activities(
            "CHEMBL941",
            &ActivityQuery {
                standard_types: vec!["Ki".into()],
                max_records: 10,
            },
            |_, _| {},
        )
        .expect("activities");

    assert!(fetched.truncated, "a cut-short walk must be reported");
    assert_eq!(fetched.total_count, Some(10_000));
    assert_eq!(fetched.records.len(), 10, "the limit is exact");
}

#[test]
fn max_records_is_exact_and_no_page_is_larger_than_it() {
    let records = numbered_activities(5, "CHEMBL941", Some("CHEMBL941"));
    let server = TestServer::start(move |target, _| filtering_reply(target, &records));
    let mut client = ChemblClient::new(ClientConfig {
        base_url: server.base_url(),
        min_request_interval: Duration::from_millis(1),
        page_size: 2,
        ..ClientConfig::new("chembl_api-tests")
    })
    .expect("client");

    for (max_records, held, truncated, pages) in [
        (0, 0, true, vec![(1, 0)]),
        (1, 1, true, vec![(1, 0)]),
        (3, 3, true, vec![(2, 0), (2, 2)]),
        // Everything, with nothing left behind.
        (5, 5, false, vec![(2, 0), (2, 2), (2, 4)]),
        (usize::MAX, 5, false, vec![(2, 0), (2, 2), (2, 4)]),
    ] {
        let before = pages_asked_for(&server).len();
        let query = ActivityQuery {
            max_records,
            ..query()
        };
        let mut last_progress = None;
        let fetched = client
            .activities("CHEMBL941", &query, |held, _| last_progress = Some(held))
            .expect("activities");
        let first: Vec<i64> = (1..=held).collect();
        assert_eq!(ids(&fetched), first, "max_records {max_records}");
        assert_eq!(fetched.truncated, truncated, "max_records {max_records}");
        assert_eq!(last_progress, usize::try_from(held).ok());
        assert_eq!(pages_asked_for(&server)[before..], pages);
    }
}

/// The `(limit, offset)` of every activity request, in order.
fn pages_asked_for(server: &TestServer) -> Vec<(usize, usize)> {
    server
        .requests()
        .iter()
        .filter(|r| r.target.contains("/activity.json"))
        .map(|r| {
            (
                query_number(&r.target, "limit"),
                query_number(&r.target, "offset"),
            )
        })
        .collect()
}

fn client_with_retries(base_url: String, max_retries: u32) -> ChemblClient {
    ChemblClient::new(ClientConfig {
        base_url,
        max_retries,
        min_request_interval: Duration::ZERO,
        initial_backoff: Duration::from_millis(1),
        max_backoff: Duration::from_millis(1),
        ..ClientConfig::new("chembl_api-tests")
    })
    .expect("client")
}

fn ids(fetched: &chembl_api::ActivityFetch) -> Vec<i64> {
    fetched.records.iter().map(|r| r.activity_id).collect()
}

#[test]
fn a_504_partway_halves_the_page_and_loses_nothing() {
    let records = numbered_activities(2_600, "CHEMBL941", Some("CHEMBL941"));
    let server = TestServer::start(move |target, _| {
        if query_number(target, "offset") >= 1_000 && query_number(target, "limit") > 500 {
            return Reply::status(504, "");
        }
        filtering_reply(target, &records)
    });
    // No retries at all: a smaller page is not a retry.
    let mut client = client_with_retries(server.base_url(), 0);
    let fetched = client
        .activities("CHEMBL941", &query(), |_, _| {})
        .expect("activities");

    assert_eq!(ids(&fetched), (1..=2_600).collect::<Vec<i64>>());
    assert_eq!(fetched.total_count, Some(2_600));
    assert!(!fetched.truncated);
    assert_eq!(
        pages_asked_for(&server),
        [
            (1000, 0),
            (1000, 1000),
            (500, 1000),
            (500, 1500),
            (500, 2000),
            (500, 2500),
        ],
        "same offset, half the size, and the smaller size is kept"
    );
}

#[test]
fn a_permanent_504_ends_with_the_usual_error() {
    for (max_retries, expected) in [
        (0, vec![1000, 500, 250]),
        (2, vec![1000, 500, 250, 250, 250]),
    ] {
        let server = TestServer::start(|_, _| Reply::status(504, ""));
        let mut client = client_with_retries(server.base_url(), max_retries);
        let error = client
            .activities("CHEMBL941", &query(), |_, _| {})
            .expect_err("must fail");
        match error {
            ApiError::RetriesExhausted {
                status, attempts, ..
            } => assert_eq!((status, attempts), (504, max_retries + 1)),
            other => panic!("unexpected error: {other}"),
        }
        let sizes: Vec<usize> = pages_asked_for(&server).iter().map(|p| p.0).collect();
        assert_eq!(sizes, expected);
    }
}

#[test]
fn a_request_that_times_out_here_also_gets_a_smaller_page() {
    // Once before any reply, once with the body half sent.
    for stalls_in_body in [false, true] {
        let records = numbered_activities(600, "CHEMBL941", Some("CHEMBL941"));
        let server = TestServer::start(move |target, _| {
            let reply = filtering_reply(target, &records);
            if query_number(target, "limit") <= 500 {
                return reply;
            }
            let stall = Duration::from_millis(2_500);
            if stalls_in_body {
                return reply.stalling_for(stall);
            }
            std::thread::sleep(stall);
            reply
        });
        let mut client = ChemblClient::new(ClientConfig {
            base_url: server.base_url(),
            max_retries: 0,
            request_timeout: Duration::from_millis(1_000),
            ..ClientConfig::new("chembl_api-tests")
        })
        .expect("client");
        let fetched = client
            .activities("CHEMBL941", &query(), |_, _| {})
            .expect("activities");
        assert_eq!(ids(&fetched), (1..=600).collect::<Vec<i64>>());
        assert_eq!(pages_asked_for(&server), [(1000, 0), (500, 0), (500, 500)]);
    }
}

#[test]
fn a_smaller_page_survives_the_switch_to_the_compounds_own_id() {
    let records = numbered_activities(600, "CHEMBL7022", None);
    let server = TestServer::start(move |target, _| {
        if query_number(target, "limit") > 250 {
            return Reply::status(504, "");
        }
        filtering_reply(target, &records)
    });
    let mut client = client_with_retries(server.base_url(), 0);
    let fetched = client
        .activities("CHEMBL7022", &query(), |_, _| {})
        .expect("activities");
    assert_eq!(ids(&fetched), (1..=600).collect::<Vec<i64>>());
    assert_eq!(
        pages_asked_for(&server),
        [
            (1000, 0),
            (500, 0),
            (250, 0),
            (250, 0),
            (250, 250),
            (250, 500)
        ]
    );
}

#[test]
fn max_records_still_marks_the_data_partial_after_a_smaller_page() {
    let records = numbered_activities(1_000, "CHEMBL941", Some("CHEMBL941"));
    let server = TestServer::start(move |target, _| {
        if query_number(target, "limit") > 250 {
            return Reply::status(504, "");
        }
        filtering_reply(target, &records)
    });
    let mut client = client_with_retries(server.base_url(), 0);
    for (max_records, held, truncated) in [(600, 600, true), (1_000, 1_000, false)] {
        let query = ActivityQuery {
            max_records,
            ..query()
        };
        let fetched = client
            .activities("CHEMBL941", &query, |_, _| {})
            .expect("activities");
        assert_eq!(
            (fetched.records.len(), fetched.truncated),
            (held, truncated)
        );
    }
}

#[test]
fn other_failures_are_retried_at_the_same_page_size() {
    for status in [429, 500, 502, 503] {
        let server = TestServer::start(move |target, count| {
            if count == 1 {
                return Reply::status(status, "");
            }
            fixture_reply(target)
        });
        let mut client = client_with_retries(server.base_url(), 1);
        client
            .activities("CHEMBL941", &query(), |_, _| {})
            .expect("activities");
        assert_eq!(pages_asked_for(&server), [(1000, 0), (1000, 0)], "{status}");
    }
}

#[test]
fn a_page_size_already_small_is_retried_not_halved() {
    let server = TestServer::start(|target, count| {
        if count == 1 {
            return Reply::status(504, "");
        }
        fixture_reply(target)
    });
    let mut client = ChemblClient::new(ClientConfig {
        base_url: server.base_url(),
        initial_backoff: Duration::from_millis(1),
        page_size: 100,
        ..ClientConfig::new("chembl_api-tests")
    })
    .expect("client");
    client
        .activities("CHEMBL941", &query(), |_, _| {})
        .expect("activities");
    assert_eq!(pages_asked_for(&server), [(100, 0), (100, 0)]);
}

#[test]
fn a_429_is_retried_with_backoff_and_then_succeeds() {
    let server = TestServer::start(|target, count| {
        if count <= 2 {
            return Reply::status(429, r#"{"error":"slow down"}"#).with_header("Retry-After", "0");
        }
        fixture_reply(target)
    });
    let mut client = fast_client(server.base_url());

    let status = client.status().expect("status after retries");
    assert_eq!(status.db_version.as_deref(), Some("ChEMBL_37"));
    assert_eq!(server.request_count(), 3, "two retries then success");
}

/// Ask a server that always fails, and report how long the client says it
/// waited and how long it really took.
fn waits_against(reply: Reply, max_retries: u32, max_backoff_ms: u64) -> (Duration, Duration) {
    let server = TestServer::start(move |_, _| reply.clone());
    let mut client = ChemblClient::new(ClientConfig {
        base_url: server.base_url(),
        max_retries,
        min_request_interval: Duration::ZERO,
        initial_backoff: Duration::from_millis(100),
        max_backoff: Duration::from_millis(max_backoff_ms),
        ..ClientConfig::new("chembl_api-tests")
    })
    .expect("client");
    let started = std::time::Instant::now();
    match client.status().expect_err("must fail") {
        ApiError::RetriesExhausted { waited, .. } => (waited, started.elapsed()),
        other => panic!("unexpected error: {other}"),
    }
}

#[test]
fn retry_after_replaces_the_backoff_and_is_capped() {
    let limited = || Reply::status(429, "").with_header("Retry-After", "60");
    let (waited, took) = waits_against(limited(), 2, 300);
    assert_eq!(
        waited,
        Duration::from_millis(600),
        "twice, capped at 300 ms"
    );
    assert!(
        took >= waited && took < Duration::from_millis(850),
        "every wait is counted, and there is one per retry: {took:?}"
    );

    let (waited, _) = waits_against(Reply::status(503, ""), 2, 300);
    assert_eq!(waited, Duration::from_millis(300), "backoff: 100 + 200 ms");
}

#[test]
fn nothing_is_waited_for_after_the_last_attempt() {
    let limited = Reply::status(503, "").with_header("Retry-After", "60");
    let (waited, took) = waits_against(limited, 0, 2_000);
    assert_eq!(waited, Duration::ZERO);
    assert!(took < Duration::from_millis(1_000), "{took:?}");
}

#[test]
fn a_retry_after_on_a_504_is_waited_for_before_the_smaller_page() {
    let server = TestServer::start(|_, _| Reply::status(504, "").with_header("Retry-After", "60"));
    let mut client = ChemblClient::new(ClientConfig {
        base_url: server.base_url(),
        max_retries: 0,
        min_request_interval: Duration::ZERO,
        max_backoff: Duration::from_millis(50),
        ..ClientConfig::new("chembl_api-tests")
    })
    .expect("client");
    let error = client
        .activities("CHEMBL941", &query(), |_, _| {})
        .expect_err("must fail");
    match error {
        // Before the pages of 500 and 250; the last attempt waits for nothing.
        ApiError::RetriesExhausted { waited, .. } => {
            assert_eq!(waited, Duration::from_millis(100));
        }
        other => panic!("unexpected error: {other}"),
    }
}

#[test]
fn errors_keep_their_cause_without_naming_the_library_behind_it() {
    use std::error::Error;
    type Cause = Box<dyn Error + Send + Sync>;

    let unreachable = {
        // Bound, then closed again: nothing listens there.
        let listener = std::net::TcpListener::bind("127.0.0.1:0").expect("bind");
        format!("http://{}", listener.local_addr().expect("address"))
    };
    let error = client_with_retries(unreachable, 0)
        .status()
        .expect_err("nothing listens");
    assert!(error.is_retryable() && error.source().is_some(), "{error}");
    match error {
        ApiError::Transport { source, .. } => {
            let _: Cause = source;
        }
        other => panic!("unexpected error: {other}"),
    }

    let server = TestServer::start(|_, _| Reply::json("not json"));
    let error = client_with_retries(server.base_url(), 0)
        .status()
        .expect_err("not JSON");
    assert!(!error.is_retryable() && error.source().is_some(), "{error}");
    match error {
        ApiError::Decode { source, .. } => {
            let _: Cause = source;
        }
        other => panic!("unexpected error: {other}"),
    }
}

#[test]
fn a_persistent_500_gives_up_with_a_retryable_error() {
    let server = TestServer::start(|_, _| Reply::status(500, r#"{"error":"boom"}"#));
    let mut client = fast_client(server.base_url());

    let error = client.status().expect_err("must fail");
    assert!(error.is_retryable(), "{error}");
    match error {
        ApiError::RetriesExhausted {
            status, attempts, ..
        } => {
            assert_eq!(status, 500);
            assert_eq!(attempts, 4, "one attempt plus three retries");
        }
        other => panic!("unexpected error: {other}"),
    }
    assert_eq!(server.request_count(), 4);
}

#[test]
fn a_404_means_absent_not_broken() {
    let server = TestServer::start(|_, _| Reply::status(404, "not found"));
    let mut client = fast_client(server.base_url());
    assert!(
        client
            .molecule_by_id("CHEMBL999999999")
            .expect("no error")
            .is_none(),
        "a missing molecule is not an error"
    );
    assert_eq!(server.request_count(), 1, "a 404 must not be retried");
}

#[test]
fn a_bad_request_is_not_retried() {
    let server = TestServer::start(|_, _| Reply::status(400, r#"{"error":"bad"}"#));
    let mut client = fast_client(server.base_url());
    let error = client.status().expect_err("must fail");
    assert!(!error.is_retryable(), "{error}");
    assert_eq!(server.request_count(), 1);
}

#[test]
fn malformed_json_is_an_error_not_a_guess() {
    let server = TestServer::start(|_, _| Reply::json("{\"chembl_db_version\": [1, 2, 3]}"));
    let mut client = fast_client(server.base_url());
    let error = client.status().expect_err("must fail");
    assert!(matches!(error, ApiError::Decode { .. }), "{error}");
}

#[test]
fn a_name_search_falls_back_to_synonyms() {
    let server = TestServer::start_with_fixtures();
    let mut client = fast_client(server.base_url());

    let matches = client.molecules_by_name("gleevec", 25).expect("search");
    let ids: Vec<&str> = matches.iter().map(|c| c.chembl_id.as_str()).collect();
    assert!(ids.contains(&"CHEMBL941"), "{ids:?}");

    let targets: Vec<String> = server.requests().into_iter().map(|r| r.target).collect();
    assert!(
        targets[0].contains("pref_name__iexact"),
        "preferred names come first: {targets:?}"
    );
    assert!(
        targets[1].contains("molecule_synonym__iexact"),
        "then synonyms: {targets:?}"
    );
}

#[test]
fn an_unknown_name_yields_no_matches_rather_than_an_error() {
    let server = TestServer::start(|_, _| Reply::json(fixture("molecule_by_name_none.json")));
    let mut client = fast_client(server.base_url());
    assert!(
        client
            .molecules_by_name("zzzznotacompound", 25)
            .expect("search")
            .is_empty()
    );
}

#[test]
fn plain_http_is_refused_for_anything_but_loopback() {
    let outcome = ChemblClient::new(ClientConfig {
        base_url: "http://www.ebi.ac.uk/chembl/api/data".to_string(),
        ..ClientConfig::new("chembl_api-tests")
    });
    match outcome {
        Ok(_) => panic!("plaintext to a public host must be refused"),
        Err(error) => assert!(matches!(error, ApiError::InvalidBaseUrl { .. }), "{error}"),
    }
}

#[test]
fn a_user_agent_that_cannot_be_sent_is_an_error_not_a_panic() {
    for agent in ["M\u{fc}ller/1.0", "my_app/1.0\nX-Other: 1", "my_app\u{7f}"] {
        match ChemblClient::new(ClientConfig::new(agent)) {
            Err(ApiError::InvalidUserAgent(refused)) => assert_eq!(refused, agent),
            Err(error) => panic!("{agent:?}: {error}"),
            Ok(_) => panic!("{agent:?} must be refused"),
        }
    }
}

#[test]
fn a_compound_name_cannot_be_smuggled_into_the_url_path() {
    let server = TestServer::start_with_fixtures();
    let mut client = fast_client(server.base_url());
    let error = client
        .molecule_by_id("CHEMBL941/../../../etc/passwd")
        .expect_err("must refuse");
    assert!(matches!(error, ApiError::InvalidChemblId(_)), "{error}");
    assert_eq!(server.request_count(), 0, "nothing may be sent");
}

/// The IDs one request asked for, in order.
fn asked_ids(request: &SeenRequest, field: &str) -> Vec<String> {
    let prefix = format!("{field}__in=");
    request
        .target
        .split(['?', '&'])
        .find_map(|part| part.strip_prefix(prefix.as_str()))
        .map(|ids| {
            ids.split("%2C")
                .map(|id| id.to_string())
                .collect::<Vec<String>>()
        })
        .unwrap_or_default()
}

fn target_ids(count: usize) -> Vec<String> {
    (1..=count).map(|n| format!("CHEMBL{n}")).collect()
}

/// Answers a batched target request with one target per ID asked for.
fn target_batch_server() -> TestServer {
    TestServer::start(|target, _| {
        if !target.contains("/target.json") {
            return Reply::status(404, "{}");
        }
        let ids: Vec<String> = target
            .split(['?', '&'])
            .find_map(|part| part.strip_prefix("target_chembl_id__in="))
            .map(|ids| ids.split("%2C").map(str::to_string).collect())
            .unwrap_or_default();
        let targets: Vec<serde_json::Value> = ids
            .iter()
            .map(|id| {
                serde_json::json!({
                    "target_chembl_id": id,
                    "pref_name": format!("Target {id}"),
                    "organism": "Homo sapiens",
                    "target_type": "SINGLE PROTEIN",
                })
            })
            .collect();
        Reply::json(serde_json::json!({ "targets": targets }).to_string())
    })
}

#[test]
fn targets_are_fetched_in_batches_and_only_the_needed_fields() {
    let server = target_batch_server();
    let mut client = fast_client(server.base_url());
    let ids = target_ids(450);

    let found = client.targets(&ids).expect("targets");
    assert_eq!(found.len(), 450, "every ID comes back once");
    let names: Vec<&str> = found.iter().map(|t| t.target.chembl_id.as_str()).collect();
    assert_eq!(names[0], "CHEMBL1");
    assert_eq!(found[0].target_type.as_deref(), Some("SINGLE PROTEIN"));

    let requests = server.requests();
    assert_eq!(requests.len(), 3, "450 IDs in batches of 200");
    let sizes: Vec<usize> = requests
        .iter()
        .map(|r| asked_ids(r, "target_chembl_id").len())
        .collect();
    assert_eq!(sizes, [200, 200, 50]);
    for request in &requests {
        assert!(
            request
                .target
                .contains("only=target_chembl_id%2Cpref_name%2Corganism%2Ctarget_type")
        );
        assert!(request.target.contains("limit=200"), "{}", request.target);
    }
    // Every ID was asked about exactly once.
    let mut asked: Vec<String> = requests
        .iter()
        .flat_map(|r| asked_ids(r, "target_chembl_id"))
        .collect();
    asked.sort();
    asked.dedup();
    assert_eq!(asked.len(), 450);
}

#[test]
fn a_slow_batch_is_asked_for_again_in_halves() {
    let state = Arc::new(Mutex::new(0usize));
    let seen = Arc::clone(&state);
    let server = TestServer::start(move |target, _| {
        let ids: Vec<&str> = target
            .split(['?', '&'])
            .find_map(|part| part.strip_prefix("target_chembl_id__in="))
            .map(|ids| ids.split("%2C").collect())
            .unwrap_or_default();
        // The first full-size batch times out; the halves succeed.
        if ids.len() > 100 {
            *seen.lock().expect("lock") += 1;
            return Reply::status(504, "<html>504</html>");
        }
        let targets: Vec<serde_json::Value> = ids
            .iter()
            .map(|id| serde_json::json!({ "target_chembl_id": id, "target_type": "CELL-LINE" }))
            .collect();
        Reply::json(serde_json::json!({ "targets": targets }).to_string())
    });
    let mut client = client_with_retries(server.base_url(), 0);

    let found = client.targets(&target_ids(200)).expect("the halves answer");
    assert_eq!(found.len(), 200, "nothing is lost when the batch shrinks");
    assert_eq!(
        *state.lock().expect("lock"),
        1,
        "the big batch is not retried"
    );
    assert_eq!(server.request_count(), 3, "one failure, then two halves");
}

#[test]
fn a_batch_that_stays_slow_fails_with_the_api_error() {
    let server = TestServer::start(|_, _| Reply::status(504, "<html>504</html>"));
    let mut client = client_with_retries(server.base_url(), 0);
    let error = client.targets(&target_ids(8)).expect_err("gives up");
    // Shrunk to one ID a request, where the usual retry rules take over.
    assert!(
        matches!(error, ApiError::RetriesExhausted { status: 504, .. }),
        "{error:?}"
    );
    let last = server.requests().pop().expect("a request");
    assert_eq!(
        asked_ids(&last, "target_chembl_id").len(),
        1,
        "{}",
        last.target
    );
}

#[test]
fn a_target_chembl_does_not_know_is_simply_absent() {
    let server = TestServer::start(|_, _| Reply::json(r#"{"targets": []}"#));
    let mut client = fast_client(server.base_url());
    assert!(
        client
            .targets(&["CHEMBL9999999".to_string()])
            .expect("no error")
            .is_empty()
    );
    assert_eq!(client.targets(&[]).expect("nothing to ask").len(), 0);
    assert_eq!(server.request_count(), 1, "an empty list costs no request");
}

#[test]
fn the_saved_target_and_assay_batches_parse() {
    let server = TestServer::start(|target, _| {
        Reply::json(fixture(if target.contains("/assay.json") {
            "assay_batch.json"
        } else {
            "target_batch.json"
        }))
    });
    let mut client = fast_client(server.base_url());

    let targets = client
        .targets(&["CHEMBL1862".to_string()])
        .expect("targets");
    let kind = |id: &str| -> Option<String> {
        targets
            .iter()
            .find(|t| t.target.chembl_id == id)
            .and_then(|t| t.target_type.clone())
    };
    assert_eq!(kind("CHEMBL1862").as_deref(), Some("SINGLE PROTEIN"));
    assert_eq!(kind("CHEMBL385").as_deref(), Some("CELL-LINE"));
    assert_eq!(kind("CHEMBL2096618").as_deref(), Some("CHIMERIC PROTEIN"));
    assert_eq!(kind("CHEMBL2111414").as_deref(), Some("PROTEIN FAMILY"));
    assert_eq!(kind("CHEMBL3879801").as_deref(), Some("NON-MOLECULAR"));
    assert_eq!(kind("CHEMBL612545").as_deref(), Some("UNCHECKED"));
    // ChEMBL sends no organism for a non-molecular target.
    let non_molecular = targets
        .iter()
        .find(|t| t.target.chembl_id == "CHEMBL3879801")
        .expect("it is there");
    assert_eq!(non_molecular.target.organism, None);

    let assays = client
        .assays(&["CHEMBL846551".to_string()])
        .expect("assays");
    let assay = assays
        .iter()
        .find(|a| a.assay_chembl_id == "CHEMBL846551")
        .expect("it is there");
    assert_eq!(assay.confidence_score, Some(4));
    assert_eq!(
        assay.confidence_description.as_deref(),
        Some("Multiple homologous protein targets may be assigned")
    );
    assert_eq!(assay.bao_label.as_deref(), Some("protein format"));
    let cells = assays
        .iter()
        .find(|a| a.assay_chembl_id == "CHEMBL1022427")
        .expect("it is there");
    assert_eq!(cells.confidence_score, Some(1));

    let assay_request = server
        .requests()
        .into_iter()
        .find(|r| r.target.contains("/assay.json"))
        .expect("an assay request");
    assert!(
        assay_request.target.contains(
            "only=assay_chembl_id%2Cconfidence_score%2Cconfidence_description%2Cbao_label"
        ),
        "{}",
        assay_request.target
    );
}
