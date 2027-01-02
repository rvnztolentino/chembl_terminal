# Captured ChEMBL responses

These files are verbatim responses from the ChEMBL web services, saved with
curl before any serde type in `crates/chembl_api/src/raw.rs` was written. The tests parse
them, so a field rename at ChEMBL fails the build instead of silently
producing nulls.

Captured on 2026-12-29 from `https://www.ebi.ac.uk/chembl/api/data`,
ChEMBL release **ChEMBL_37** (released 2026-05-01). `molecule_CHEMBL941_only.json`,
`molecule_by_name_imatinib.json` and `molecule_by_synonym_gleevec.json` were
captured again on 2027-01-02, once `molecule_structures` was asked for.

- `status.json` — `/status.json`
- `molecule_CHEMBL941.json` — `/molecule/CHEMBL941.json`, the full payload
  including `molecule_structures` and the molfile
- `molecule_CHEMBL941_only.json` — the same molecule with the `only=` field
  selection this program actually sends
- `molecule_by_name_imatinib.json` — `/molecule.json?pref_name__iexact=imatinib`
- `molecule_by_synonym_gleevec.json` —
  `/molecule.json?molecule_synonyms__molecule_synonym__iexact=gleevec`, which
  returns the parent and its mesylate salt
- `molecule_by_name_none.json` — a search that matches nothing
- `activity_CHEMBL941_full_record.json` — one `/activity.json` record with
  every field ChEMBL returns
- `activity_CHEMBL941_page.json` — 300 activity records for CHEMBL941,
  containing exact, censored, missing-value, ChEMBL-flagged, potential-duplicate
  and mutant-variant rows
- `target_CHEMBL1862.json` — `/target/CHEMBL1862.json`

`activity_CHEMBL941_page.json` is served by the loopback test server in
`crates/chembl_api/tests/support/mod.rs`; only its `page_meta` block is rewritten there, so the
records themselves are always the ones ChEMBL sent.

## Licence and attribution

This data is from ChEMBL (EMBL-EBI) and is licensed under the Creative Commons
Attribution-ShareAlike 3.0 Unported licence (CC BY-SA 3.0),
https://creativecommons.org/licenses/by-sa/3.0/. It is redistributed here
unmodified, under that licence, for testing. These files are kept out of the
package published to crates.io.

ChEMBL asks that ChEMBL IDs are preserved and that the release number is
clearly displayed; both are stated above and by the program itself on every
run.

Primary citation, as named by ChEMBL's `REQUIRED.ATTRIBUTION`:

> Mendez D, Gaulton A, Bento AP, Chambers J, De Veij M, Félix E, Magariños MP,
> Mosquera JF, Mutowo P, Nowotka M, Gordillo-Marañón M, Hunter F, Junco L,
> Mugumbate G, Rodriguez-Lopez M, Atkinson F, Bosc N, Radoux CJ,
> Segura-Cabrera A, Hersey A, Leach AR. ChEMBL: towards direct deposition of
> bioassay data. Nucleic Acids Research 2019;47(D1):D930–D940.
> doi:10.1093/nar/gky1075

This release: https://doi.org/10.6019/CHEMBL.database.37

## Re-capturing

If ChEMBL changes a field, re-capture rather than edit by hand, for example:

```bash
curl -sS -A "chembl_terminal/0.1.0 (fixture capture)" \
  "https://www.ebi.ac.uk/chembl/api/data/status.json" \
  -o crates/chembl_api/tests/fixtures/status.json
```

Then run `cargo test` and fix whatever breaks.
