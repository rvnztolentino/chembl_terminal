# chembl_api

A small, blocking Rust client for the [ChEMBL](https://www.ebi.ac.uk/chembl/)
REST API, returning compounds, targets and bioactivity records as typed structs.
Unofficial, and not affiliated with ChEMBL or EMBL-EBI.

## Install

```bash
cargo add chembl_api
```

Requires Rust 1.89 or newer. No API key is needed.

## Usage

```rust,no_run
use chembl_api::{ActivityQuery, ApiError, ChemblClient, ClientConfig};

fn main() -> Result<(), ApiError> {
    // Identify your own program to ChEMBL.
    let config = ClientConfig::new("my_app/1.0 (+https://example.org/my_app)");
    let mut client = ChemblClient::new(config)?;

    let query = ActivityQuery {
        standard_types: vec!["Ki".into()],
        max_records: 1_000,
    };
    let fetched = client.activities("CHEMBL113", &query, |_, _| {})?;

    for record in fetched.records.iter().filter(|r| r.has_exact_value()) {
        println!("{:?} {:?} {}", record.value, record.units, record.target.display_name());
    }
    Ok(())
}
```

Also available: `status`, `molecule_by_id`, `molecules_by_name`, `target_by_id`
and `target_detail`, which returns a target's UniProt accessions.

## Notes

- Some values are bounds (`>` or `<`). Check `has_exact_value()` before doing
  arithmetic.
- Never pool Ki, Kd, IC50 and EC50, or different units, assay types or mutants.
- ChEMBL matches measurement types case-sensitively. Ki, Kd, IC50, EC50 and
  Potency are corrected for you; any other type is sent as typed.
- Given a parent compound, `activities` includes its salts and other forms.
  `molecule_chembl_id` is the form that was tested.
- `assay_variant_mutation` names the mutant used, such as `T315I`;
  `assay_variant_accession` is the protein it is numbered against.
- `fetched.truncated` is true when `max_records` cut the results short.
- Requests run one at a time, at least 350 ms apart, and retry on 429 and 5xx.
  Large compounds can take over a minute.

## Licence and citation

The code is MIT licensed. ChEMBL data is
[CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). Keep the ChEMBL
IDs, state the release number, and cite:

- Mendez D, et al. *Nucleic Acids Res.* 2019.
  [doi:10.1093/nar/gky1075](https://doi.org/10.1093/nar/gky1075)
- Zdrazil B, et al. *Nucleic Acids Res.* 2024.
  [doi:10.1093/nar/gkad1004](https://doi.org/10.1093/nar/gkad1004)
- Davies M, et al. *Nucleic Acids Res.* 2015.
  [doi:10.1093/nar/gkv352](https://doi.org/10.1093/nar/gkv352)
