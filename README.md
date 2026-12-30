# chembl_terminal

Explore compound–target bioactivity data from
[ChEMBL](https://www.ebi.ac.uk/chembl/) in your terminal. Look up a compound by
name, trade name or ChEMBL ID and get its records summarised per target.

## Setup

You need [Rust](https://rustup.rs) 1.89 or newer and a C compiler. No API key is
required.

```bash
git clone https://github.com/rvnztolentino/chembl_terminal.git
cd chembl_terminal
cargo install --path .
```

## Usage

```bash
chembl caffeine              # look up a compound
chembl tui imatinib          # explore the results interactively
chembl caffeine --offline    # answer from the cache only
chembl caffeine --json       # machine-readable output
chembl status                # check ChEMBL is reachable
chembl cache status          # see what is cached
```

Narrow the results with filters:

```bash
chembl caffeine --organism "Homo sapiens" --assay-type B --activity-type Ki
```

Large compounds can take over a minute on the first run. Results are then cached
in `~/.cache/chembl-terminal/chembl.sqlite3`; set `CHEMBL_TERMINAL_CACHE` or pass
`--cache-path` to move it. See `chembl --help` for every option.

## Interactive view

| Key | Action |
|---|---|
| `Enter` | Records behind a row |
| `p` | Protein behind a row |
| `/` | Search |
| `f` | Filter |
| `s` | Sort |
| `?` | Help |
| `q` | Quit |

The protein screen shows what the protein does and its reference sequence, with
the mutated residues marked. To try, open `chembl tui imatinib`, type `/t315i`,
press `Enter`, then `p`.

A mutation is marked only where the sequence holds the residue ChEMBL names.
Anything that disagrees is listed with its reason instead.

## Reading results

- Ki, Kd, IC50 and EC50 are never mixed, nor are different assay types, units or
  mutant forms of a target.
- Salts and other forms of a compound are pooled with it. The results say how
  many records come from other forms, and which ones.
- Every median is a summary, shown with its sample size and spread.
- Bounds (`>` or `<`) are flagged but never averaged as exact values.
- Missing data is counted, never estimated.
- Records ChEMBL flags as questionable are left out of summaries by default;
  potential duplicates are counted.
- Active filters are always printed with the results.

## Development

The ChEMBL client is a separate library in
[`crates/chembl_api`](crates/chembl_api). Tests run offline against saved
responses:

```bash
cargo test
```

## Licence and citation

The code is [MIT](LICENSE) licensed. The data, including the saved test
responses, has its own licences.

**ChEMBL** (compounds, targets, bioactivity):
[CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). Keep the ChEMBL
IDs, state the release number, and cite:

- Mendez D, et al. *Nucleic Acids Res.* 2019.
  [doi:10.1093/nar/gky1075](https://doi.org/10.1093/nar/gky1075)
- Zdrazil B, et al. *Nucleic Acids Res.* 2024.
  [doi:10.1093/nar/gkad1004](https://doi.org/10.1093/nar/gkad1004)
- Davies M, et al. *Nucleic Acids Res.* 2015.
  [doi:10.1093/nar/gkv352](https://doi.org/10.1093/nar/gkv352)

**[UniProt](https://www.uniprot.org)** (protein sequences and descriptions):
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite:

- The UniProt Consortium. *Nucleic Acids Res.* 2025.
  [doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010)
