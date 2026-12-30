//! `chembl_terminal` — explore compound–target bioactivity data from ChEMBL.
//!
//! Layering:
//!
//! * [`chembl_api`] — a separate crate with the plain types, every HTTP
//!   request and every byte of ChEMBL JSON parsing. It cannot see this crate,
//!   so it cannot depend on [`ui`] or know ratatui exists.
//! * [`analysis`] — filtering, grouping and summarising, all pure.
//! * [`cache`] — the SQLite copy that makes a second run work offline.
//! * [`uniprot`] — a second, equally polite client, for the protein sequence
//!   and description ChEMBL does not serve.
//! * [`protein`] — placing ChEMBL's mutation strings onto that sequence.
//! * [`app`] — ties these together into a [`app::Report`].
//! * [`ui`] — rendering only; consumes the plain types above.
//!
//! # Scientific rules this crate enforces
//!
//! Measurements of different `standard_type` (Ki, Kd, IC50, EC50), different
//! assay types, different units and different mutants are never pooled. Every aggregate carries
//! `n` and its spread. A median is labelled a summary, never a measurement.
//! Censored records (`>`, `<`) are flagged or dropped, never treated as exact.
//! Missing data is counted and stated, never interpolated. Every filter is
//! printed with the flag that changes it.

pub mod analysis;
pub mod app;
pub mod cache;
pub mod protein;
pub mod ui;
pub mod uniprot;
pub mod util;

/// How this program identifies itself to ChEMBL.
pub fn user_agent() -> String {
    format!(
        "{}/{} (Rust CLI for ChEMBL bioactivity data; +{})",
        env!("CARGO_PKG_NAME"),
        env!("CARGO_PKG_VERSION"),
        env!("CARGO_PKG_REPOSITORY")
    )
}

/// ChEMBL data licence, as stated by EBI.
///
/// <https://chembl.gitbook.io/chembl-interface-documentation/about> and the
/// `LICENSE` file shipped with every ChEMBL release.
pub const LICENSE_NAME: &str = "CC BY-SA 3.0 Unported";
pub const LICENSE_URL: &str = "https://creativecommons.org/licenses/by-sa/3.0/";

/// The citation ChEMBL's `REQUIRED.ATTRIBUTION` file asks for.
pub const CITATION_PRIMARY: &str = "Mendez D, Gaulton A, Bento AP, Chambers J, De Veij M, Félix E, \
Magariños MP, Mosquera JF, Mutowo P, Nowotka M, Gordillo-Marañón M, Hunter F, Junco L, \
Mugumbate G, Rodriguez-Lopez M, Atkinson F, Bosc N, Radoux CJ, Segura-Cabrera A, Hersey A, \
Leach AR. ChEMBL: towards direct deposition of bioassay data. Nucleic Acids Res. 2019 \
47(D1):D930-D940. doi:10.1093/nar/gky1075";

/// The current database paper ChEMBL's FAQ asks users to cite.
pub const CITATION_DATABASE: &str = "Zdrazil B, et al. The ChEMBL Database in 2023. \
Nucleic Acids Res. 2024;52(D1):D1180-D1192. doi:10.1093/nar/gkad1004";

/// The paper for the web services this program calls.
pub const CITATION_WEB_SERVICES: &str = "Davies M, Nowotka M, Papadatos G, Dedman N, Gaulton A, \
Atkinson F, Bellis L, Overington JP. ChEMBL web services: streamlining access to drug discovery \
data and utilities. Nucleic Acids Res. 2015;43(W1):W612-W620. doi:10.1093/nar/gkv352";

/// What ChEMBL asks of anything that incorporates its data.
pub const ATTRIBUTION_NOTE: &str = "ChEMBL asks that ChEMBL IDs are preserved and that the \
release number is clearly displayed; both are shown with every result.";
