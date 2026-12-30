# Captured UniProt responses

Verbatim responses from the UniProt REST API, saved with curl before the serde
types in `src/uniprot.rs` were written. The tests parse them, so a field rename
at UniProt fails the build instead of silently producing a protein with no
description.

Captured on 2026-12-30 from `https://rest.uniprot.org`, UniProt release
**2026_04** (released 04-November-2026).

- `uniprot_P00519_P11274.json` — `/uniprotkb/accessions?accessions=P00519,P11274`
  with the `fields=` selection this program sends: ABL1 and BCR, the two
  proteins of the Bcr/Abl fusion target. Includes the canonical sequences the
  mutation positions are checked against.

The ChEMBL fixtures live in `crates/chembl_api/tests/fixtures/` and are under a
different licence.

## Licence and attribution

This data is from UniProt and is licensed under the Creative Commons
Attribution 4.0 International licence (CC BY 4.0),
https://creativecommons.org/licenses/by/4.0/. It is redistributed here
unmodified, under that licence, for testing.

Citation, as asked for by <https://www.uniprot.org/help/publications>:

> The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025.
> Nucleic Acids Research 2025;53(D1):D609–D617. doi:10.1093/nar/gkae1010

UniProt makes no warranty as to the correctness of the data, and states that
its medical and genetic information is for research and educational purposes
only, not for medical advice, diagnosis or treatment.

## Re-capturing

If UniProt changes a field, re-capture rather than edit by hand:

```bash
curl -sS -A "chembl_terminal/0.1.0 (fixture capture)" -H "Accept-Encoding: identity" \
  "https://rest.uniprot.org/uniprotkb/accessions?accessions=P00519%2CP11274&fields=accession%2Creviewed%2Cprotein_name%2Cgene_primary%2Corganism_name%2Clength%2Csequence%2Ccc_function&format=json" \
  -o tests/fixtures/uniprot_P00519_P11274.json
```

`Accept-Encoding: identity` is needed because UniProt's cache can answer with a
gzip body and no `Content-Encoding` header; the program sends the same header
for that reason.

Then run `cargo test` and fix whatever breaks.
