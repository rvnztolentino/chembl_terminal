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
    // Identify your own program to ChEMBL, in plain ASCII.
    let config = ClientConfig::new("my_app/1.0 (+https://example.org/my_app)");
    let mut client = ChemblClient::new(config)?;

    let query = ActivityQuery {
        standard_types: vec!["Ki".into()],
        max_records: 1_000,
    };
    let fetched = client.activities("CHEMBL113", &query, |_, _| {})?;

    for record in fetched.records.iter().filter(|r| r.has_exact_value()) {
        if let (Some(value), Some(units)) = (record.value, &record.units) {
            println!("{value} {units} {}", record.target.display_name());
        }
    }
    Ok(())
}
```

Also available: `status`, `molecule_by_id`, `molecules_by_name`, `target_by_id`,
`target_detail`, which returns a target's UniProt accessions, and `targets` and
`assays`, which look up many IDs at once for `target_type` and ChEMBL's assay
confidence score.

## Notes

- Some values are bounds (`>` or `<`). Check `has_exact_value()` before doing
  arithmetic.
- Never pool Ki, Kd, IC50 and EC50, or different units, assay types or mutants.
- Measurement types are case-sensitive. `canonical_standard_type` corrects the
  common ones (Ki, IC50, GI50, MIC, Km and others); anything else is sent as
  typed, so an empty result may be the spelling.
- A target's `target_type` says what the record measures. Only `SINGLE PROTEIN`
  and `PROTEIN COMPLEX` are a potency at a named protein; `CELL-LINE` and
  `ORGANISM` are phenotypic readouts.
- `activity_comment` can report an inactive result with no value at all. That is
  a result, not missing data.
- `pchembl_value` is ChEMBL's own; do not compute your own from a bound.
- `activities` includes a parent compound's salts. `molecule_chembl_id` is the
  form that was tested.
- `assay_variant_mutation` names the mutant used, such as `T315I`.
- `max_records` is an exact limit; `fetched.truncated` is true when it cut the
  results short. An ID ChEMBL does not know gives an empty list.
- `canonical_smiles` is `None` when ChEMBL has no structure, as for antibodies.
- Requests run one at a time and are retried when ChEMBL is busy. Most take
  several seconds, and large compounds over a minute.
- Text is returned as ChEMBL sends it. Remove control characters before printing.
- Match the enums with a `_` arm, since they may gain variants. The returned
  structs may gain fields: end a pattern with `..`, and build one with its
  constructor, such as `ActivityRecord::new`, then assign the rest.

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
