"""
workflow/scripts/assign_antigens.py — Stage 3: antigen assignment from H5AD.

Reads the dextramer feature counts from the processed H5AD and writes
results/tables/antigen_assignments_{cohort}.parquet.
"""
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
import numpy as np

sys.path.insert(0, str(Path(__file__).parents[3] / "src"))
from apmat_cd4.feature_barcodes import assign_antigen


def main():
    sm = snakemake  # noqa: F821
    adata = ad.read_h5ad(sm.input.h5ad)

    # Dextramer counts are expected in obsm['dextramer'] or a dedicated AnnData layer.
    # If not present, we produce a placeholder assignment table.
    if "dextramer" in adata.obsm:
        counts_df = pd.DataFrame(
            adata.obsm["dextramer"],
            index=adata.obs_names,
        )
    else:
        # No dextramer data found; produce empty table with correct schema
        counts_df = pd.DataFrame(
            np.zeros((adata.n_obs, 1), dtype=int),
            index=adata.obs_names,
            columns=["no_dextramer"],
        )

    assignments = assign_antigen(
        counts_df,
        min_top_fraction=sm.params.min_top_fraction,
    )

    Path(sm.output.parquet).parent.mkdir(parents=True, exist_ok=True)
    assignments.reset_index().to_parquet(sm.output.parquet, index=False)


if __name__ == "__main__":
    main()
