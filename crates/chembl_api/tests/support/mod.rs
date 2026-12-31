//! A tiny loopback HTTP server that replays the saved ChEMBL fixtures.
//!
//! It exists so the client's paging, retry and error handling can be tested
//! without touching the real ChEMBL service.

#![allow(dead_code)]

use std::io::{BufRead, BufReader, Read, Write};
use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Duration;

/// One HTTP reply.
#[derive(Debug, Clone)]
pub struct Reply {
    pub status: u16,
    pub body: String,
    pub headers: Vec<(String, String)>,
    /// Wait this long halfway through the body.
    pub stall: Duration,
}

impl Reply {
    pub fn json(body: impl Into<String>) -> Self {
        Self {
            status: 200,
            body: body.into(),
            headers: vec![("Content-Type".to_string(), "application/json".to_string())],
            stall: Duration::ZERO,
        }
    }

    pub fn status(status: u16, body: impl Into<String>) -> Self {
        Self {
            status,
            body: body.into(),
            headers: vec![("Content-Type".to_string(), "application/json".to_string())],
            stall: Duration::ZERO,
        }
    }

    pub fn with_header(mut self, name: &str, value: &str) -> Self {
        self.headers.push((name.to_string(), value.to_string()));
        self
    }

    pub fn stalling_for(mut self, stall: Duration) -> Self {
        self.stall = stall;
        self
    }
}

/// A request as the server saw it.
#[derive(Debug, Clone)]
pub struct SeenRequest {
    pub target: String,
    pub user_agent: Option<String>,
    pub accept: Option<String>,
}

pub struct TestServer {
    pub port: u16,
    requests: Arc<Mutex<Vec<SeenRequest>>>,
    shutdown: Arc<AtomicBool>,
}

impl TestServer {
    /// Start a server whose handler maps a request target to a reply.
    pub fn start<F>(handler: F) -> Self
    where
        F: Fn(&str, usize) -> Reply + Send + Sync + 'static,
    {
        let listener = TcpListener::bind("127.0.0.1:0").expect("bind loopback");
        let port = listener.local_addr().expect("local addr").port();
        let requests: Arc<Mutex<Vec<SeenRequest>>> = Arc::new(Mutex::new(Vec::new()));
        let shutdown = Arc::new(AtomicBool::new(false));

        let thread_requests = Arc::clone(&requests);
        let thread_shutdown = Arc::clone(&shutdown);
        let handler = Arc::new(handler);

        thread::spawn(move || {
            for stream in listener.incoming() {
                if thread_shutdown.load(Ordering::Relaxed) {
                    break;
                }
                let Ok(stream) = stream else { continue };
                let requests = Arc::clone(&thread_requests);
                let handler = Arc::clone(&handler);
                thread::spawn(move || serve_one(stream, requests, handler));
            }
        });

        Self {
            port,
            requests,
            shutdown,
        }
    }

    /// Serve the saved fixtures: ChEMBL paths map to files under
    /// `tests/fixtures/`.
    pub fn start_with_fixtures() -> Self {
        Self::start(|target, _count| fixture_reply(target))
    }

    pub fn base_url(&self) -> String {
        format!("http://127.0.0.1:{}", self.port)
    }

    pub fn requests(&self) -> Vec<SeenRequest> {
        self.requests
            .lock()
            .map(|guard| guard.clone())
            .unwrap_or_default()
    }

    pub fn request_count(&self) -> usize {
        self.requests().len()
    }
}

impl Drop for TestServer {
    fn drop(&mut self) {
        self.shutdown.store(true, Ordering::Relaxed);
        // Unblock the accept loop.
        let _ = std::net::TcpStream::connect(("127.0.0.1", self.port));
    }
}

fn serve_one<F>(mut stream: TcpStream, requests: Arc<Mutex<Vec<SeenRequest>>>, handler: Arc<F>)
where
    F: Fn(&str, usize) -> Reply + Send + Sync + 'static,
{
    let mut reader = BufReader::new(match stream.try_clone() {
        Ok(clone) => clone,
        Err(_) => return,
    });

    let mut request_line = String::new();
    if reader.read_line(&mut request_line).is_err() || request_line.trim().is_empty() {
        return;
    }
    let target = request_line
        .split_whitespace()
        .nth(1)
        .unwrap_or("/")
        .to_string();

    let mut user_agent = None;
    let mut accept = None;
    let mut content_length = 0usize;
    loop {
        let mut line = String::new();
        if reader.read_line(&mut line).is_err() || line == "\r\n" || line == "\n" || line.is_empty()
        {
            break;
        }
        let lower = line.to_ascii_lowercase();
        if let Some(value) = lower.strip_prefix("user-agent:") {
            user_agent = Some(line[11..].trim().to_string());
            let _ = value;
        } else if let Some(value) = lower.strip_prefix("accept:") {
            accept = Some(line[7..].trim().to_string());
            let _ = value;
        } else if let Some(value) = lower.strip_prefix("content-length:") {
            content_length = value.trim().parse().unwrap_or(0);
        }
    }
    if content_length > 0 {
        let mut body = vec![0u8; content_length];
        let _ = reader.read_exact(&mut body);
    }

    let count = {
        let mut guard = match requests.lock() {
            Ok(guard) => guard,
            Err(poisoned) => poisoned.into_inner(),
        };
        guard.push(SeenRequest {
            target: target.clone(),
            user_agent,
            accept,
        });
        guard.len()
    };

    let reply = handler(&target, count);
    let mut head = format!(
        "HTTP/1.1 {} {}\r\nContent-Length: {}\r\nConnection: close\r\n",
        reply.status,
        reason(reply.status),
        reply.body.len()
    );
    for (name, value) in &reply.headers {
        head.push_str(&format!("{name}: {value}\r\n"));
    }
    head.push_str("\r\n");

    let _ = stream.write_all(head.as_bytes());
    let (first, rest) = reply.body.as_bytes().split_at(reply.body.len() / 2);
    let _ = stream.write_all(first);
    if !reply.stall.is_zero() {
        let _ = stream.flush();
        thread::sleep(reply.stall);
    }
    let _ = stream.write_all(rest);
    let _ = stream.flush();
}

fn reason(status: u16) -> &'static str {
    match status {
        200 => "OK",
        404 => "Not Found",
        429 => "Too Many Requests",
        500 => "Internal Server Error",
        502 => "Bad Gateway",
        503 => "Service Unavailable",
        504 => "Gateway Timeout",
        _ => "Status",
    }
}

/// Directory holding the responses captured from the real API.
pub fn fixtures_dir() -> PathBuf {
    // The terminal app's tests include this file too, from the workspace
    // root, and keep fixtures of their own beside these. Look for a response
    // only this directory holds rather than for the directory itself.
    let package = Path::new(env!("CARGO_MANIFEST_DIR"));
    let own = package.join("tests/fixtures");
    if own.join("status.json").is_file() {
        own
    } else {
        package.join("crates/chembl_api/tests/fixtures")
    }
}

pub fn fixture(name: &str) -> String {
    let path = fixtures_dir().join(name);
    std::fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("fixture {} is unreadable: {error}", path.display()))
}

/// Map a request target onto the saved fixtures.
///
/// `page_meta` of the activity page is rewritten so the fixture describes
/// itself as a single complete page; the records themselves are untouched.
pub fn fixture_reply(target: &str) -> Reply {
    let path = target.split('?').next().unwrap_or(target);
    let query = target.split_once('?').map(|(_, q)| q).unwrap_or("");

    if path.ends_with("/status.json") {
        return Reply::json(fixture("status.json"));
    }
    if path.ends_with("/molecule/CHEMBL941.json") {
        return Reply::json(fixture("molecule_CHEMBL941_only.json"));
    }
    if path.ends_with("/target/CHEMBL1862.json") {
        return Reply::json(fixture("target_CHEMBL1862.json"));
    }
    if path.ends_with("/molecule.json") {
        if query.contains("pref_name__iexact=imatinib") {
            return Reply::json(fixture("molecule_by_name_imatinib.json"));
        }
        if query.contains("molecule_synonym__iexact=gleevec") {
            return Reply::json(fixture("molecule_by_synonym_gleevec.json"));
        }
        return Reply::json(fixture("molecule_by_name_none.json"));
    }
    if path.ends_with("/target.json") {
        return Reply::json(batch_reply(
            "targets",
            "target_chembl_id",
            "target_batch.json",
            query,
        ));
    }
    if path.ends_with("/assay.json") {
        return Reply::json(batch_reply(
            "assays",
            "assay_chembl_id",
            "assay_batch.json",
            query,
        ));
    }
    if path.ends_with("/activity.json") {
        let offset: usize = query
            .split('&')
            .find_map(|part| part.strip_prefix("offset="))
            .and_then(|value| value.parse().ok())
            .unwrap_or(0);
        return Reply::json(activity_page(offset));
    }
    Reply::status(404, "{}")
}

/// A bulk lookup answered from the saved batch fixture: every ID asked for
/// that the fixture holds, in ChEMBL's own wording. An ID the fixture does
/// not hold is absent from the answer, as it would be from ChEMBL's.
pub fn batch_reply(list: &str, field: &str, fixture_name: &str, query: &str) -> String {
    let asked: Vec<String> = query
        .split('&')
        .find_map(|part| part.strip_prefix(&format!("{field}__in=")))
        .map(|ids| {
            ids.split("%2C")
                .map(|id| id.replace("%2C", ",").to_string())
                .collect()
        })
        .unwrap_or_default();
    let saved: serde_json::Value =
        serde_json::from_str(&fixture(fixture_name)).expect("fixture parses");
    let entries: Vec<serde_json::Value> = saved[list]
        .as_array()
        .cloned()
        .unwrap_or_default()
        .into_iter()
        .filter(|entry| {
            entry[field]
                .as_str()
                .is_some_and(|id| asked.iter().any(|wanted| wanted == id))
        })
        .collect();
    serde_json::json!({
        "page_meta": { "limit": 200, "offset": 0, "previous": null, "next": null,
                       "total_count": entries.len() },
        list: entries,
    })
    .to_string()
}

/// The 300-record fixture as page 0; later offsets are empty, as ChEMBL's
/// own paging would be once the records run out.
pub fn activity_page(offset: usize) -> String {
    let mut page: serde_json::Value =
        serde_json::from_str(&fixture("activity_CHEMBL941_page.json")).expect("fixture parses");
    let records = page["activities"].as_array().cloned().unwrap_or_default();
    let total = records.len();

    if offset >= total {
        page["activities"] = serde_json::Value::Array(Vec::new());
    }
    page["page_meta"] = serde_json::json!({
        "limit": 1000,
        "offset": offset,
        "previous": serde_json::Value::Null,
        "next": serde_json::Value::Null,
        "total_count": total,
    });
    serde_json::to_string(&page).expect("page serialises")
}

/// Number of activity records in the page fixture.
pub fn fixture_activity_count() -> usize {
    let page: serde_json::Value =
        serde_json::from_str(&fixture("activity_CHEMBL941_page.json")).expect("fixture parses");
    page["activities"].as_array().map(Vec::len).unwrap_or(0)
}

/// A captured record with its identity changed, for tests that need forms,
/// types or IDs the page fixture does not hold. The measurement itself stays
/// as ChEMBL sent it.
pub fn activity_as(
    activity_id: i64,
    molecule: &str,
    parent: Option<&str>,
    standard_type: &str,
) -> serde_json::Value {
    let page: serde_json::Value =
        serde_json::from_str(&fixture("activity_CHEMBL941_page.json")).expect("fixture parses");
    let mut record = page["activities"][0].clone();
    record["activity_id"] = serde_json::json!(activity_id);
    record["molecule_chembl_id"] = serde_json::json!(molecule);
    record["parent_molecule_chembl_id"] = serde_json::json!(parent);
    record["standard_type"] = serde_json::json!(standard_type);
    record
}

/// `count` captured records numbered from 1, for paging tests.
pub fn numbered_activities(
    count: i64,
    molecule: &str,
    parent: Option<&str>,
) -> Vec<serde_json::Value> {
    let template = activity_as(1, molecule, parent, "IC50");
    (1..=count)
        .map(|id| {
            let mut record = template.clone();
            record["activity_id"] = serde_json::json!(id);
            record
        })
        .collect()
}

/// A whole number from a request's query string, such as `limit`.
pub fn query_number(target: &str, name: &str) -> usize {
    target
        .split(['?', '&'])
        .find_map(|part| part.strip_prefix(name)?.strip_prefix('='))
        .and_then(|value| value.parse().ok())
        .unwrap_or_else(|| panic!("no {name} in {target}"))
}

/// Answer an `/activity.json` request from `records` the way ChEMBL does:
/// IDs and `standard_type` match exactly, case included, and the rows are
/// paged. Any other request gets the saved fixtures.
pub fn filtering_reply(target: &str, records: &[serde_json::Value]) -> Reply {
    let (path, query) = target.split_once('?').unwrap_or((target, ""));
    if !path.ends_with("/activity.json") {
        return fixture_reply(target);
    }
    let param = |name: &str| -> Option<String> {
        query.split('&').find_map(|part| {
            let (key, value) = part.split_once('=')?;
            (key == name).then(|| value.replace("%2C", ",").replace("%20", " "))
        })
    };
    let matches = |record: &serde_json::Value, field: &str| {
        param(field).is_none_or(|wanted| record[field].as_str() == Some(wanted.as_str()))
    };
    let types = param("standard_type__in");
    let found: Vec<&serde_json::Value> = records
        .iter()
        .filter(|r| matches(r, "molecule_chembl_id") && matches(r, "parent_molecule_chembl_id"))
        .filter(|r| {
            types.as_deref().is_none_or(|types| {
                types
                    .split(',')
                    .any(|t| r["standard_type"].as_str() == Some(t))
            })
        })
        .collect();

    let number = |name: &str| param(name).and_then(|value| value.parse::<usize>().ok());
    let offset = number("offset").unwrap_or(0);
    let limit = number("limit").unwrap_or(1000);
    let page: Vec<&serde_json::Value> = found.iter().skip(offset).take(limit).copied().collect();
    let next = (offset + page.len() < found.len()).then_some("/next");
    Reply::json(
        serde_json::json!({
            "activities": page,
            "page_meta": {
                "limit": limit,
                "offset": offset,
                "previous": serde_json::Value::Null,
                "next": next,
                "total_count": found.len(),
            },
        })
        .to_string(),
    )
}
