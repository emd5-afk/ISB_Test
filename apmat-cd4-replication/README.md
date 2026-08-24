# APMAT-CD4 Replication

Computational replication of:

> Rongyu Zhang et al., "Whole-protein screening and multi-modal profiling of antigen-specific
> CD4+ T cells at single-cell resolution," *Nature Communications* **17**, 3979 (2026).
> DOI: [10.1038/s41467-026-72396-7](https://doi.org/10.1038/s41467-026-72396-7)

## Overview

This repository implements a Python-first, Snakemake-orchestrated pipeline to replicate the
published single-cell CD4+ T-cell analyses from processed H5AD objects (Track A) and
optionally from raw FASTQ reads (Track B).

Key design decisions:
- **AnnData/H5AD** for the cell × gene expression matrix.
- **DuckDB + Parquet** for metadata, annotations, and summary tables.
- **Snakemake** for reproducible end-to-end execution.
- **Pandera** schema validation on all tabular outputs.
- **pytest** for unit, integration, and regression tests.

## Quickstart

```bash
# Install uv (https://github.com/astral-sh/uv)
curl -LsSf https://astral.sh/uv/install.sh | sh

# Create the virtual environment and install all dependencies
uv sync

# Run the full Track A workflow
snakemake --cores 4 --use-conda

# Run tests
uv run pytest tests/
```

## Public data

| Accession | File | Size |
|-----------|------|------|
| GSM9578550 | `covid_single_cell.h5ad` | 64.5 MB |
| GSM9578551 | `hpv_single_cell.h5ad` | 138.6 MB |
| BioProject | PRJNA1435430 | SRA raw reads |

Download with:

```bash
snakemake --cores 1 data/external/covid_single_cell.h5ad data/external/hpv_single_cell.h5ad
```

## Repository layout

```
apmat-cd4-replication/
├── README.md
├── LICENSE
├── CITATION.cff
├── pyproject.toml
├── uv.lock
├── Snakefile
├── config/           # pipeline parameters; edit before running
├── data/
│   ├── external/     # downloaded public inputs (git-ignored)
│   ├── interim/      # generated matrices (git-ignored)
│   └── metadata/     # small versioned manifests
├── workflow/         # Snakemake rules, conda envs, helper scripts
├── src/apmat_cd4/    # importable Python library
├── notebooks/        # numbered exploratory notebooks
├── sql/              # DuckDB schema and report queries
├── tests/            # unit, integration, and regression tests
├── results/          # figures, tables, QC reports (git-ignored)
└── docs/             # methods crosswalk and deviations ledger
```

## Two replication tracks

**Track A – processed-data reproduction** (recommended starting point)  
Uses the two deposited H5AD objects plus supplementary tables to reproduce cell counts,
UMAPs, phenotype annotations, clonotype/antigen summaries, immunogenicity ranking, and
reported correlations.

**Track B – raw-read reconstruction**  
Starts from SRA FASTQ and regenerates gene-expression, feature-barcode, TCR, hashtag,
antigen, and donor-assignment outputs. Maintains two selectable sub-implementations:
`original_compatible` (Cell Ranger 3.1.0 / VarTrix / Vireo) and
`open_stack` (STARsolo / CITE-seq-Count / TRUST4 / cellSNP-lite / Vireo).

## Reproducibility gaps

Several analysis choices are not fully specified in the paper. See
[`docs/methods_crosswalk.md`](docs/methods_crosswalk.md) for a per-requirement status table
and [`docs/deviations.md`](docs/deviations.md) for all known deviations between the
published and replicated results.

## License

This replication code is released under the [MIT License](LICENSE).  
The original paper is © 2026 the authors; the primer-design notebook retains its own
(currently unlicensed) terms — see Section 2 of the plan for details.
