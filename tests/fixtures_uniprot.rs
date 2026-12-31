//! The UniProt client, against the response saved in `tests/fixtures/`.
//!
//! The fixture is a verbatim reply from `rest.uniprot.org`, so a field rename
//! there fails this test instead of quietly producing an entry with no
//! description.

#[path = "../crates/chembl_api/tests/support/mod.rs"]
mod support;

use std::time::Duration;

use chembl_terminal::protein::{Substitution, place};
use chembl_terminal::uniprot::{UniprotClient, UniprotConfig, normalise_accession};
use support::{Reply, TestServer};

fn fixture() -> String {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/uniprot_P00519_P11274.json");
    std::fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("fixture {} is unreadable: {error}", path.display()))
}

fn client(server: &TestServer) -> UniprotClient {
    UniprotClient::new(UniprotConfig {
        base_url: server.base_url(),
        min_request_interval: Duration::from_millis(1),
        ..UniprotConfig::new("chembl_terminal test")
    })
    .expect("client")
}

#[test]
fn a_real_response_becomes_a_protein_with_its_sequence_and_description() {
    let server = TestServer::start(|_target, _count| {
        Reply::json(fixture()).with_header("x-uniprot-release", "2026_04")
    });
    let entries = client(&server)
        .proteins(&["P00519".to_string(), "P11274".to_string()])
        .expect("entries");

    assert_eq!(entries.len(), 2);
    let abl1 = &entries[0];
    assert_eq!(abl1.accession, "P00519");
    assert_eq!(abl1.gene.as_deref(), Some("ABL1"));
    assert_eq!(abl1.name.as_deref(), Some("Tyrosine-protein kinase ABL1"));
    assert_eq!(abl1.organism.as_deref(), Some("Homo sapiens"));
    assert!(abl1.reviewed, "P00519 is a Swiss-Prot entry");
    assert_eq!(abl1.length(), 1130);
    assert_eq!(abl1.release.as_deref(), Some("2026_04"));
    assert!(
        abl1.function
            .as_deref()
            .is_some_and(|text| text.starts_with("Non-receptor tyrosine-protein kinase")),
        "{:?}",
        abl1.function
    );

    let bcr = &entries[1];
    assert_eq!(bcr.accession, "P11274");
    assert_eq!(bcr.gene.as_deref(), Some("BCR"));
    assert_eq!(bcr.length(), 1271);
}

#[test]
fn the_imatinib_resistance_mutations_land_on_the_real_sequence() {
    let server = TestServer::start(|_target, _count| Reply::json(fixture()));
    let entries = client(&server)
        .proteins(&["P00519".to_string()])
        .expect("entries");
    let abl1 = &entries[0];

    // Every mutant ChEMBL records for imatinib against ABL1, checked against
    // the sequence UniProt actually returned.
    let variants: Vec<String> = [
        "T315I",
        "E255K",
        "Q252H",
        "Y253F",
        "H396P",
        "M351T",
        "G250E",
        "F317L",
        "UNDEFINED MUTATION",
    ]
    .iter()
    .map(|m| m.to_string())
    .collect();
    let placed = place(&variants, &abl1.sequence);

    assert_eq!(
        placed.positions(),
        vec![250, 252, 253, 255, 315, 317, 351, 396]
    );
    assert_eq!(
        placed.unplaced.len(),
        1,
        "only the unnamed mutant is unplaced: {:?}",
        placed.unplaced
    );
    for site in &placed.placed {
        assert_eq!(
            site.residue_in(&abl1.sequence),
            Some(site.from),
            "{} must sit on its own residue",
            site.label
        );
    }
}

#[test]
fn a_position_from_another_numbering_is_reported_rather_than_marked() {
    let server = TestServer::start(|_target, _count| Reply::json(fixture()));
    let entries = client(&server)
        .proteins(&["P00519".to_string()])
        .expect("entries");
    let sequence = &entries[0].sequence;

    // EGFR's L858R is written L834R in the older numbering. Against ABL1 it
    // is simply wrong, and must not be marked on a residue that disagrees.
    let placed = place(&["L834R".to_string()], sequence);
    assert!(placed.placed.is_empty(), "{placed:?}");
    assert_eq!(placed.unplaced.len(), 1);
    let note = placed.unplaced[0].describe();
    assert!(note.contains("L834R"), "{note}");
    assert!(note.contains("not marked"), "{note}");

    let real = Substitution::parse("T315I").expect("parses");
    assert!(real.fits(sequence));
}

#[test]
fn an_accession_uniprot_does_not_know_is_absent_rather_than_invented() {
    let server = TestServer::start(|_target, _count| Reply::json(r#"{"results":[]}"#));
    let entries = client(&server)
        .proteins(&["P00519".to_string()])
        .expect("entries");
    assert!(entries.is_empty());
}

#[test]
fn accessions_are_checked_before_a_request_is_made() {
    let server = TestServer::start(|_target, _count| Reply::json(fixture()));
    let mut client = client(&server);
    assert!(client.proteins(&["not an accession".to_string()]).is_err());
    assert_eq!(server.request_count(), 0, "nothing may reach the network");
    assert_eq!(
        normalise_accession("p00519").ok().as_deref(),
        Some("P00519")
    );
}

#[test]
fn one_request_covers_every_accession_asked_for() {
    let server = TestServer::start(|_target, _count| Reply::json(fixture()));
    client(&server)
        .proteins(&[
            "P00519".to_string(),
            "P11274".to_string(),
            "P00519".to_string(),
        ])
        .expect("entries");
    assert_eq!(server.request_count(), 1);
    let request = &server.requests()[0];
    assert!(request.target.contains("P00519%2CP11274"), "{request:?}");
    assert!(
        request.target.contains("cc_function"),
        "the description must be asked for: {request:?}"
    );
    assert!(
        request
            .user_agent
            .as_deref()
            .is_some_and(|agent| agent.contains("chembl_terminal")),
        "{request:?}"
    );
}

#[test]
fn a_server_error_is_retried_then_reported() {
    let server = TestServer::start(|_target, count| {
        if count <= 2 {
            Reply::status(503, "{}")
        } else {
            Reply::json(fixture())
        }
    });
    let mut client = UniprotClient::new(UniprotConfig {
        base_url: server.base_url(),
        min_request_interval: Duration::from_millis(1),
        initial_backoff: Duration::from_millis(1),
        max_backoff: Duration::from_millis(2),
        ..UniprotConfig::new("chembl_terminal test")
    })
    .expect("client");
    let entries = client.proteins(&["P00519".to_string()]).expect("entries");
    assert_eq!(entries.len(), 2);
    assert_eq!(server.request_count(), 3);
}

/// `cargo test --test fixtures_uniprot -- --ignored --nocapture live_uniprot`
///
/// UniProt's cache has been seen to answer with a gzip body and no
/// `Content-Encoding` header; this asks the real service, so that regression
/// can be found again.
#[test]
fn retry_after_is_honoured_once_per_retry_and_never_after_the_last() {
    let took = |max_retries: u32, retry_after: Option<&'static str>| {
        let server = TestServer::start(move |_target, _count| {
            let reply = Reply::status(429, "");
            match retry_after {
                Some(value) => reply.with_header("Retry-After", value),
                None => reply,
            }
        });
        let mut client = UniprotClient::new(UniprotConfig {
            base_url: server.base_url(),
            max_retries,
            min_request_interval: Duration::ZERO,
            initial_backoff: Duration::from_millis(10),
            max_backoff: Duration::from_millis(400),
            ..UniprotConfig::new("chembl_terminal test")
        })
        .expect("client");
        let started = std::time::Instant::now();
        client
            .proteins(&["P00519".to_string()])
            .expect_err("must fail");
        started.elapsed()
    };
    let waited = took(1, Some("60"));
    assert!(
        waited >= Duration::from_millis(400) && waited < Duration::from_millis(750),
        "one capped wait: {waited:?}"
    );
    assert!(took(0, Some("60")) < Duration::from_millis(300));
    assert!(took(1, None) < Duration::from_millis(300), "plain backoff");
}

#[test]
#[ignore = "talks to the real UniProt service"]
fn live_uniprot_answers_with_readable_json() {
    let mut client =
        UniprotClient::new(UniprotConfig::new("chembl_terminal test")).expect("client");
    let entries = client
        .proteins(&["P00519".to_string()])
        .expect("UniProt answered");
    let abl1 = &entries[0];
    println!(
        "{} {} {} residues, release {:?}",
        abl1.accession,
        abl1.short_label(),
        abl1.length(),
        abl1.release
    );
    assert_eq!(abl1.gene.as_deref(), Some("ABL1"));
    assert_eq!(abl1.length(), 1130);
    assert!(abl1.function.is_some());
    assert!(
        Substitution::parse("T315I")
            .expect("parses")
            .fits(&abl1.sequence),
        "T315I must sit on threonine 315 of the live sequence"
    );
}
