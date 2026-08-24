"""
tests/integration/test_pipeline.py — integration test: tiny matrix through the full pipeline.
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import pytest

from apmat_cd4.qc import run_qc_pipeline
from apmat_cd4.feature_barcodes import assign_antigen, assign_hashtag
from apmat_cd4.tcr import define_clonotypes, clonotype_size


def _make_tiny_adata(n_obs: int = 50, n_vars: int = 200, seed: int = 42) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    X = sp.random(n_obs, n_vars, density=0.4, format="csr",
                   random_state=rng).astype(np.float32)
    for i in range(n_obs):
        if X[i].nnz == 0:
            X[i, 0] = 1.0
    var_names = [f"gene_{i}" for i in range(n_vars)]
    var_names[0] = "MT-ND1"
    adata = ad.AnnData(X=X)
    adata.var_names = var_names
    return adata


def test_qc_pipeline_runs():
    """The QC + normalization pipeline should complete without errors."""
    adata = _make_tiny_adata()
    result = run_qc_pipeline(
        adata,
        min_genes=1,      # relaxed to keep synthetic cells
        max_genes=200,
        max_mito_fraction=0.99,
        min_cells_per_gene=1,
        target_sum=10_000,
    )
    assert result.n_obs > 0
    assert "counts" in result.layers
    assert "log1p_10k" in result.layers


def test_antigen_assignment_pipeline():
    """Antigen assignment should run on a synthetic counts matrix."""
    rng = np.random.default_rng(0)
    counts = pd.DataFrame(
        rng.integers(0, 50, size=(20, 5)),
        columns=[f"AG{i}" for i in range(5)],
        index=[f"cell_{i}" for i in range(20)],
    )
    result = assign_antigen(counts, min_top_fraction=0.20)
    assert "assigned" in result.columns
    assert result["top_fraction"].between(0, 1).all()


def test_hashtag_assignment_pipeline():
    """Hashtag assignment should run on a synthetic counts matrix."""
    rng = np.random.default_rng(1)
    counts = pd.DataFrame(
        rng.integers(0, 100, size=(15, 3)),
        columns=["HT1", "HT2", "HT3"],
        index=[f"cell_{i}" for i in range(15)],
    )
    result = assign_hashtag(counts)
    assert "assigned" in result.columns


def test_tcr_clonotype_pipeline():
    """Clonotype assignment should run on a minimal AIRR-style DataFrame."""
    df = pd.DataFrame(
        {
            "cell_id": ["c1", "c1", "c2", "c2"],
            "chain": ["TRA", "TRB", "TRA", "TRB"],
            "junction_aa": ["CDR3A1", "CDR3B1", "CDR3A1", "CDR3B1"],
            "v_call": ["V1", "V2", "V1", "V2"],
            "j_call": ["J1", "J2", "J1", "J2"],
            "productive": [True, True, True, True],
            "duplicate_count": [5, 5, 3, 3],
        }
    )
    df = define_clonotypes(df)
    sizes = clonotype_size(df)
    assert sizes["size"].max() == 2  # c1 and c2 are the same clonotype
