# Methods Crosswalk

This document maps every Methods statement in Zhang et al. 2026 to an
executable requirement, records its specification status, and lists the
configuration key or code location that implements it.

Status values:
- **specified** — fully described in the paper; implemented directly.
- **inferred** — not stated explicitly; a reasonable default is used; flagged in config.
- **recovered_from_h5ad** — recovered by inspecting the deposited H5AD.
- **unknown** — not stated and not recoverable; sensitivity analysis performed.

---

## Stage 4 — QC and Normalization

| Requirement | Paper text | Status | Config key / code |
|---|---|---|---|
| Min genes per cell | "< 200 detected genes" | specified | `qc.min_genes` |
| Max genes per cell | "> 5000 detected genes" | specified | `qc.max_genes` |
| Max mito fraction | "mitochondrial fraction > 15 %" | specified | `qc.max_mito_fraction` |
| Min cells per gene | "fewer than three cells" | specified | `qc.min_cells_per_gene` |
| Normalization target | "10,000 counts" | specified | `normalization.target_sum` |
| Log transform | "log1p" | specified | `normalization.log_transform` |

## Stage 5 — Clustering and Embedding

| Requirement | Paper text | Status | Config key / code |
|---|---|---|---|
| HVG method | not specified | unknown | `clustering.hvg_method` |
| Number of HVGs | not specified | inferred | `clustering.n_top_genes` |
| Number of PCs | not specified | inferred | `clustering.n_pcs` |
| KNN neighbors | not specified | inferred | `clustering.n_neighbors` |
| Distance metric | not specified | inferred | `clustering.metric` |
| UMAP seed | not specified | inferred | `clustering.umap_seed` |
| Leiden resolution | not specified | inferred | `clustering.leiden_resolution` |

## Stage 3 — Antigen Assignment

| Requirement | Paper text | Status | Config key / code |
|---|---|---|---|
| Antigen threshold | "top dextramer > 20 %" | specified | `antigen.min_top_fraction` |

## Stage 3 — Hashtag / Timepoint Assignment

| Requirement | Paper text | Status | Config key / code |
|---|---|---|---|
| Margin method | "highest hashtag exceeds second by 5 %" | unknown | `hashtag.margin_method` |
| Margin value | "5 %" | unknown | `hashtag.margin_value` |

## Stage 6 — TCR / Clonotype

| Requirement | Paper text | Status | Config key / code |
|---|---|---|---|
| Clonotype definition | "paired CDR3α + CDR3β + V/J" | inferred | `tcr.clonotype_definition` |
| Productive contigs only | implied | inferred | `tcr.productive_only` |

## Stage 7 — Immunogenicity

| Requirement | Paper text | Status | Config key / code |
|---|---|---|---|
| Score bins | "log2 rank-to-score 0–5" | inferred | `immunogenicity.n_score_bins` |
| Tie-breaking | not specified | unknown | `immunogenicity.tie_breaking` |
| Adjustment rules | not specified | unknown | see `immunogenicity.py` |
