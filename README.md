# chembl_terminal

Explore compound-target bioactivity data from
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
chembl tui imatinib          # explore the results interactively
chembl caffeine              # print a summary table
chembl caffeine --offline    # answer from the cache only
chembl caffeine --json       # machine-readable output
chembl cache status          # see what is cached
```

Narrow the results with filters:

```bash
chembl caffeine --organism "Homo sapiens" --assay-type B --activity-type Ki
```

Large compounds can take over a minute on the first run. Results are cached in
`~/.cache/chembl-terminal/`. See `chembl --help` for every option.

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

The protein screen shows what the protein does and its sequence, with mutated
residues marked. To try it, open `chembl tui imatinib`, type `/t315i`, press
`Enter`, then `p`.

## Reading results

Rows are grouped by target type, most reliable first. Only single proteins and
complexes show potency at a named protein. Cell rows describe a response of the
whole cell.

- Medians are summaries, shown with sample size (`N`) and spread.
  Concentrations use a log scale.
- Ki, Kd, IC50, EC50, assay types, units and mutants are never mixed.
- IC50 and EC50 depend on assay conditions. Compare papers with care.
- Bounds (`>`), inactive results and missing values are counted, never averaged.
- Duplicates and flagged records are left out of medians
  (`--include-duplicates`, `--include-flagged`).
- pCHEMBL is ChEMBL's own value, never computed here.

| Flag | Meaning |
|---|---|
| `½` | Under half the records gave a number. The median may look too potent. |
| `↔` | Values too spread out for one median |
| `↑` | Reciprocal unit, such as `M-1`. A larger value usually means tighter binding. |
| `¬n` | Records reported inactive |
| `&n` | Records on another form, such as a salt |

`--limit` applies per section. `--show-records` lists the measurements.
`--assay-confidence=7` hides rows ChEMBL scores below 7 of 9.

## Development

The ChEMBL client is a separate library in
[`crates/chembl_api`](crates/chembl_api). Tests run offline:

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
