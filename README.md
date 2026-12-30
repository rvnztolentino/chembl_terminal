# chembl_terminal

Explore compound–target bioactivity data from
[ChEMBL](https://www.ebi.ac.uk/chembl/) in your terminal. Look up a compound by
name, trade name or ChEMBL ID and get its activity records summarised per
target, as a table or JSON. Results are cached for offline use.

## Setup

You need [Rust](https://rustup.rs) 1.89 or newer and a C compiler, which builds
the bundled SQLite. No API key is required.

```bash
git clone https://github.com/rvnztolentino/chembl_terminal.git
cd chembl_terminal
cargo install --path .
```

This installs the `chembl` command.

## Usage

```bash
chembl caffeine              # look up a compound
chembl tui caffeine          # explore the results interactively
chembl caffeine --offline    # answer from the cache only
chembl caffeine --json       # machine-readable output
chembl status                # check ChEMBL is reachable
chembl cache status          # see what is cached
```

Narrow the results with filters:

```bash
chembl caffeine --organism "Homo sapiens" --assay-type B --activity-type Ki
```

Large compounds can take over a minute on the first run. See `chembl --help`
for every option.

In the interactive view, press `Enter` to see the records behind a row, `p` for
the protein behind it, `/` to search, `f` to filter, `s` to sort, `?` for help
and `q` to quit.

## The protein screen

Pressing `p` on a row shows the protein ChEMBL names for that target: what it
does, its sequence, and where the mutations in these records sit on it. The
mutated residues are marked, with the selected row's own mutant highlighted.

A mutation is marked only where the sequence holds the residue ChEMBL names.
Papers sometimes number a different isoform, so anything that disagrees is
listed with its reason instead of being marked somewhere wrong.

Sequences and descriptions come from [UniProt](https://www.uniprot.org),
fetched once per protein and cached alongside the activity records.

The cache lives at `~/.cache/chembl-terminal/chembl.sqlite3`. Set
`CHEMBL_TERMINAL_CACHE` or pass `--cache-path` to move it.

## Data sources

- Compounds, targets and bioactivity records: ChEMBL.
- Protein sequences and descriptions: UniProt, which is where ChEMBL's
  accessions and the mutation numbering point.

Every screen says which of the two it is showing, and when it was fetched.

## Reading results

- Ki, Kd, IC50 and EC50 are never mixed, nor are different assay types, units or
  mutant forms of a target.
- Every median is a summary, shown with its sample size and spread.
- Bounds (`>` or `<`) are flagged but never averaged as exact values.
- Missing data is counted, never estimated.
- Records ChEMBL flags as questionable are left out of summaries by default;
  potential duplicates are counted.
- Active filters are always printed with the results.

## Development

The ChEMBL client is a separate library in
[`crates/chembl_api`](crates/chembl_api); the terminal app is in `src/`. Tests
run offline against saved ChEMBL responses:

```bash
cargo test
```

## Licence and citation

The code is [MIT](LICENSE) licensed. The data has two licences, and neither is
the code's.

ChEMBL data, including the saved responses in
`crates/chembl_api/tests/fixtures/`, is
[CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). If you use the
data, keep the ChEMBL IDs, state the release number, and cite:

- Mendez D, et al. ChEMBL: towards direct deposition of bioassay data.
  *Nucleic Acids Res.* 2019.
  [doi:10.1093/nar/gky1075](https://doi.org/10.1093/nar/gky1075)
- Zdrazil B, et al. The ChEMBL Database in 2023. *Nucleic Acids Res.* 2024.
  [doi:10.1093/nar/gkad1004](https://doi.org/10.1093/nar/gkad1004)
- Davies M, et al. ChEMBL web services. *Nucleic Acids Res.* 2015.
  [doi:10.1093/nar/gkv352](https://doi.org/10.1093/nar/gkv352)

Protein sequences and descriptions, including the saved response in
`tests/fixtures/`, are from UniProt under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite:

- The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025.
  *Nucleic Acids Res.* 2025.
  [doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010)
