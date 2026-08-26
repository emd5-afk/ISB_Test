"""
workflow/scripts/qc_normalize.py — Stage 4: QC and normalization.

Reads one H5AD, applies QC filtering and normalization, and writes:
  - data/interim/{cohort}_qc.h5ad
  - results/tables/cells_{cohort}.parquet
  - results/qc/qc_{cohort}.tsv
"""
import sys
from pathlib import Path

import anndata as ad
import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[3] / "src"))
from apmat_cd4.qc import run_qc_pipeline
from apmat_cd4.io import obs_to_parquet, save_h5ad


def main():
    sm = snakemake  # noqa: F821
    adata = ad.read_h5ad(sm.input.h5ad)

    n_cells_before = adata.n_obs
    n_genes_before = adata.n_vars

    adata = run_qc_pipeline(
        adata,
        min_genes=sm.params.min_genes,
        max_genes=sm.params.max_genes,
        max_mito_fraction=sm.params.max_mito,
        min_cells_per_gene=sm.params.min_cells,
        target_sum=sm.params.target_sum,
    )

    save_h5ad(adata, sm.output.h5ad)
    obs_to_parquet(adata, sm.output.cells_parquet)

    summary = pd.DataFrame([{
        "cohort": Path(sm.input.h5ad).stem.replace("_single_cell", ""),
        "n_cells_before": n_cells_before,
        "n_genes_before": n_genes_before,
        "n_cells_after": adata.n_obs,
        "n_genes_after": adata.n_vars,
        "pct_cells_kept": 100.0 * adata.n_obs / max(n_cells_before, 1),
    }])
    Path(sm.output.summary).parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(sm.output.summary, sep="\t", index=False)


if __name__ == "__main__":
    main()
