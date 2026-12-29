# chembl_terminal

A command-line tool for exploring compound–target bioactivity data from
[ChEMBL](https://www.ebi.ac.uk/chembl/). It resolves a compound by name, trade
name or ChEMBL ID, fetches its curated activity records, and summarises them
per target, assay type, measurement type and unit — as a terminal table or as
JSON. A local SQLite cache makes every repeat question answerable offline.

## Tech stack

Rust (edition 2024, rustc 1.85+), with `clap` for the CLI, `ureq` for blocking
HTTPS over rustls, `serde`/`serde_json` for the ChEMBL payloads, `rusqlite`
with the `bundled` feature for the cache, and `thiserror` for error types. The
only external service is the ChEMBL REST API.

## Setup

1. Install Rust if you do not have it: <https://rustup.rs>. Nothing else is
   needed — SQLite is compiled in, so there is no system library to install.
2. Clone and enter the repository:

   ```bash
   git clone https://github.com/rvnztolentino/chembl_terminal.git
   cd chembl_terminal
   ```

3. Build the release binary:

   ```bash
   cargo build --release
   ```

   It lands at `target/release/chembl`.

4. Optionally put it on your `PATH` as `chembl`:

   ```bash
   cargo install --path .
   ```

5. Confirm it works, and that ChEMBL is reachable:

   ```bash
   ./target/release/chembl status
   ```

## How to run

The first run for a compound fetches from ChEMBL and fills the cache. Start
with something small — caffeine has about 500 records and takes seconds, while
imatinib has 2,696 and can take ChEMBL up to 90 seconds to serve:

```bash
chembl caffeine
```

The same question again, from the cache, with no network access at all:

```bash
chembl caffeine --offline
```

Narrow it down — human targets, binding assays, Ki only — and list the
activity IDs behind each row:

```bash
chembl imatinib --organism "Homo sapiens" --assay-type B --activity-type Ki --show-records
```

Machine-readable output, same numbers:

```bash
chembl caffeine --json
```

Inspect or empty the cache:

```bash
chembl cache status
chembl cache clear
```

Run `chembl --help` for everything. The options worth knowing:

- `--activity-type Ki,Kd,IC50,EC50|all` — measurement types to keep. Use
  ChEMBL's own spelling; its API matches `standard_type` case-sensitively.
- `--assay-type B,F,A,T,P,U|all` — binding, functional, ADMET, toxicity,
  physicochemical, unassigned.
- `--organism "Homo sapiens"` — keep one organism. Targets with no organism
  recorded are then excluded, and counted.
- `--censored flag|drop|only` — what to do with records reporting a bound
  (`>` or `<`). Default `flag`.
- `--include-flagged` — let records carrying a ChEMBL data-validity warning
  into the summaries.
- `--exclude-duplicates` — drop records ChEMBL marks as potential duplicates.
- `--limit N` / `--show-records` — how many groups to print, and whether to
  list the records behind them.
- `--offline`, `--refresh`, `--no-cache`, `--max-age 12h` — cache behaviour.
- `--max-records N` — stop after N records. A truncated walk is reported, not
  hidden.
- `--json` — JSON output, schema version 1.

Exit codes: `0` success, `2` compound not found, `3` nothing cached for an
offline run, `4` network failure, `64` bad usage, `1` anything else.

## Configuration

There are no API keys or accounts: the ChEMBL web services are open. Two
environment variables are read, and both have flag equivalents:

- `CHEMBL_TERMINAL_CACHE` — path to the cache database. Overridden by
  `--cache-path`.
- `XDG_CACHE_HOME` — base directory when the above is unset. The default
  location is `${XDG_CACHE_HOME:-~/.cache}/chembl-terminal/chembl.sqlite3`,
  created with `0700` because it records what you searched for.

`--api-base` points the client at a different endpoint. It requires HTTPS
except for loopback hosts, which exist so the HTTP behaviour can be tested.

## How the numbers are handled

These rules are enforced in code and covered by tests, because the whole point
of the tool is to not mislead:

- Measurements are grouped by target, assay type, `standard_type` and unit, and
  never pooled across any of them. Ki, Kd, IC50 and EC50 each get their own
  row, as do binding and functional assays, and nM is never mixed with
  µg·mL⁻¹.
- Every summary carries its sample size and spread. A median over one point
  prints `n=1, no spread`, so it cannot be read as a median over forty.
- A median is labelled a summary of separate experiments, never a measurement.
- Every filter in force is printed with the flag that changes it. Nothing is
  dropped silently.
- Censored records (`>`, `>=`, `<`, `<=`) are counted and listed but never
  summarised, and `--censored drop` leaves every median unchanged.
- Missing values, missing relations and ChEMBL-flagged records are counted and
  stated. Nothing is interpolated or imputed.
- Every result states the ChEMBL release, whether it came from the network or
  the cache, and when it was fetched.

Two defaults are judgement calls rather than ChEMBL's own: records with a
`data_validity_comment` are counted but kept out of the summaries, and records
marked `potential_duplicate` do count towards `n`. Both are stated on every run
and both have a flag.

## Project layout

`src/domain.rs` holds the plain types. `src/api/` does every HTTP request and
all ChEMBL JSON parsing — it imports nothing from `src/ui/` and does not know
any UI toolkit exists. `src/analysis.rs` is pure filtering and summarising,
`src/cache.rs` is the SQLite layer, and `src/app.rs` decides between cache and
network and produces the `Report` that `src/ui/` renders as text or JSON. A
ratatui front end can be added under `src/ui/` without touching the API layer.
There is no `unwrap()`, `expect()` or `panic!()` outside test code.

## Tests

```bash
cargo test
```

The suite needs no network. Unit tests sit beside the code; the integration
suites cover parsing and analysis against captured ChEMBL responses
(`tests/fixtures_parse.rs`, including a hand-checked median), client behaviour
against a loopback replay server — paging, de-duplication, 429 and 5xx backoff,
404 handling, User-Agent, URL-path safety (`tests/http_contract.rs`) — and the
real binary end to end, including offline operation and exit codes
(`tests/cli_end_to_end.rs`).

The fixtures in `tests/fixtures/` were captured with curl before any type was
written, so a field rename at ChEMBL fails the tests rather than silently
yielding nulls. See `tests/fixtures/README.md` to re-capture them.

## Being a polite client

ChEMBL is a free public service run by EMBL-EBI. This client sends a
descriptive `User-Agent`, issues one request at a time with no concurrency
anywhere, waits at least 350 ms between requests, backs off exponentially on
429 and 5xx while honouring `Retry-After`, asks only for the fields it uses so
molfile blobs stay off the wire, pages with a stable ordering, caps both the
record count and the response body size, and caches so repeat questions cost
the service nothing.

## Data source, licence and citation

Data comes from the ChEMBL REST API at
`https://www.ebi.ac.uk/chembl/api/data`, using the `/molecule`, `/activity`,
`/target` and `/status` endpoints.

ChEMBL data is made available under the
[Creative Commons Attribution-ShareAlike 3.0 Unported licence (CC BY-SA 3.0)](https://creativecommons.org/licenses/by-sa/3.0/),
and use of the EBI web services is additionally subject to
[EMBL-EBI's terms of use](https://www.ebi.ac.uk/about/terms-of-use). ChEMBL
also includes compound property calculations derived from commercial software;
observe those terms for the calculated properties.

ChEMBL's `REQUIRED.ATTRIBUTION` asks that, where ChEMBL is incorporated into
other works, ChEMBL IDs are preserved and the release number is clearly
displayed. Both are shown with every result, in text and in JSON.

The primary citation it names:

> Mendez D, Gaulton A, Bento AP, Chambers J, De Veij M, Félix E, Magariños MP,
> Mosquera JF, Mutowo P, Nowotka M, Gordillo-Marañón M, Hunter F, Junco L,
> Mugumbate G, Rodriguez-Lopez M, Atkinson F, Bosc N, Radoux CJ,
> Segura-Cabrera A, Hersey A, Leach AR. ChEMBL: towards direct deposition of
> bioassay data. *Nucleic Acids Research* 2019;47(D1):D930–D940.
> doi:[10.1093/nar/gky1075](https://doi.org/10.1093/nar/gky1075)

The current database paper, which ChEMBL's FAQ asks users to cite:

> Zdrazil B, Felix E, Hunter F, Manners EJ, Blackshaw J, Corbett S, de Veij M,
> Ioannidis H, Lopez DM, Mosquera JF, Magarinos MP, Bosc N, Arcila R,
> Kizilören T, Gaulton A, Bento AP, Adasme MF, Monecke P, Landrum GA,
> Leach AR. The ChEMBL Database in 2023: a drug discovery platform spanning
> multiple bioactivity data types and time periods. *Nucleic Acids Research*
> 2024;52(D1):D1180–D1192.
> doi:[10.1093/nar/gkad1004](https://doi.org/10.1093/nar/gkad1004)

And for the web services themselves:

> Davies M, Nowotka M, Papadatos G, Dedman N, Gaulton A, Atkinson F, Bellis L,
> Overington JP. ChEMBL web services: streamlining access to drug discovery
> data and utilities. *Nucleic Acids Research* 2015;43(W1):W612–W620.
> doi:[10.1093/nar/gkv352](https://doi.org/10.1093/nar/gkv352)

To cite a specific release, use its DOI — ChEMBL 37 is
[10.6019/CHEMBL.database.37](https://doi.org/10.6019/CHEMBL.database.37).

## Licence

This repository's own code and documentation are MIT licensed; see
[LICENSE](LICENSE). The captured ChEMBL responses under `tests/fixtures/`
remain ChEMBL data under CC BY-SA 3.0, as described above and in
`tests/fixtures/README.md`.
