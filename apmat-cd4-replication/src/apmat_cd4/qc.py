"""
qc.py — gene-expression quality-control and normalization.

Published thresholds (Zhang et al. 2026 Methods):
  - Exclude cells with < 200 or > 5000 detected genes.
  - Exclude cells with mitochondrial fraction > 15 %.
  - Exclude genes detected in fewer than 3 cells.
  - Library-size normalize to 10,000 counts.
  - Apply natural-log (log1p) transformation.
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import scanpy as sc
import pandas as pd


_MITO_PREFIX = "MT-"


def compute_qc_metrics(adata: ad.AnnData) -> ad.AnnData:
    """Add per-cell and per-gene QC metrics to *adata*.

    Adds to ``adata.obs``:
      - ``n_genes_by_counts``
      - ``total_counts``
      - ``pct_counts_mt``

    Adds to ``adata.var``:
      - ``n_cells_by_counts``
      - ``mt`` (bool: True for mitochondrial genes)
    """
    adata.var["mt"] = adata.var_names.str.upper().str.startswith(_MITO_PREFIX)
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        percent_top=None,
        log1p=False,
        inplace=True,
    )
    return adata


def filter_cells(
    adata: ad.AnnData,
    min_genes: int = 200,
    max_genes: int = 5000,
    max_mito_fraction: float = 0.15,
) -> ad.AnnData:
    """Remove cells that fail QC thresholds.

    Parameters
    ----------
    adata:
        AnnData with QC metrics already computed (see :func:`compute_qc_metrics`).
    min_genes:
        Minimum number of detected genes (inclusive).
    max_genes:
        Maximum number of detected genes (inclusive).
    max_mito_fraction:
        Maximum allowed mitochondrial fraction (inclusive), e.g. ``0.15`` for 15 %.

    Returns
    -------
    Filtered AnnData (copy).
    """
    pct_mt_col = "pct_counts_mt"
    n_genes_col = "n_genes_by_counts"

    if pct_mt_col not in adata.obs.columns:
        raise ValueError(
            f"Column '{pct_mt_col}' not found in adata.obs. "
            "Run compute_qc_metrics() first."
        )

    mask = (
        (adata.obs[n_genes_col] >= min_genes)
        & (adata.obs[n_genes_col] <= max_genes)
        & (adata.obs[pct_mt_col] <= max_mito_fraction * 100)
    )
    return adata[mask].copy()


def filter_genes(adata: ad.AnnData, min_cells: int = 3) -> ad.AnnData:
    """Remove genes detected in fewer than *min_cells* cells.

    Parameters
    ----------
    adata:
        AnnData object.
    min_cells:
        Minimum number of cells a gene must be detected in (inclusive).
    """
    sc.pp.filter_genes(adata, min_cells=min_cells)
    return adata


def normalize_and_log(
    adata: ad.AnnData,
    target_sum: float = 10_000,
) -> ad.AnnData:
    """Library-size normalize and log1p-transform the expression matrix.

    Stores the raw counts in ``adata.layers['counts']`` (if not already present),
    library-size-normalized values in ``adata.layers['norm_10k']``, and the
    log1p-transformed values in ``adata.X`` and ``adata.layers['log1p_10k']``.

    Parameters
    ----------
    adata:
        AnnData object with raw counts in ``adata.X``.
    target_sum:
        Total counts per cell after normalization.
    """
    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()

    sc.pp.normalize_total(adata, target_sum=target_sum)
    adata.layers["norm_10k"] = adata.X.copy()

    sc.pp.log1p(adata)
    adata.layers["log1p_10k"] = adata.X.copy()

    return adata


def run_qc_pipeline(
    adata: ad.AnnData,
    min_genes: int = 200,
    max_genes: int = 5000,
    max_mito_fraction: float = 0.15,
    min_cells_per_gene: int = 3,
    target_sum: float = 10_000,
) -> ad.AnnData:
    """Run the complete QC and normalization pipeline.

    Runs in order:
    1. :func:`compute_qc_metrics`
    2. :func:`filter_cells`
    3. :func:`filter_genes`
    4. :func:`normalize_and_log`

    Returns
    -------
    QC-filtered and normalized AnnData.
    """
    adata = compute_qc_metrics(adata)
    adata = filter_cells(adata, min_genes=min_genes, max_genes=max_genes,
                         max_mito_fraction=max_mito_fraction)
    adata = filter_genes(adata, min_cells=min_cells_per_gene)
    adata = normalize_and_log(adata, target_sum=target_sum)
    return adata
