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

- Rows are split into sections by what ChEMBL calls the target: single proteins
  and complexes, then chimeric proteins, families, cells and organisms, then
  unchecked and non-molecular. Only the first two are a potency at a named
  protein; a cell row is a phenotypic readout. `--limit` applies per section.
- Ki, Kd, IC50 and EC50 are never mixed, nor are assay types, units or mutants.
  A target's rows stay together, Ki and Kd first.
- IC50 and EC50 depend on assay conditions (ATP concentration, cell seeding,
  incubation time); Ki and Kd do not. Km is a substrate constant.
- Every median is a summary, with its sample size and spread. Concentrations use
  a log-scale median: 1 and 10,000 nM give 100.
- Bounds (`>`), missing values and inactive results (`¬n`) are counted, never
  averaged or estimated.
- `½` marks a median resting on fewer than half of the row's records. It reads
  more potent than the row. `↔` marks values spanning over 100-fold.
- pCHEMBL is ChEMBL's own value, never computed here.
- Duplicates and flagged records are left out of medians
  (`--include-duplicates`, `--include-flagged`). Salts are pooled, counted `&n`.
- `--show-records` lists the measurements. `--assay-confidence` adds a CONF
  column, ChEMBL's assay confidence (0 to 9) for the rows shown; `=7` hides
  those below 7.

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
