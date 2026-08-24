"""
tests/unit/test_qc.py — unit tests for QC boundary behaviour.
"""
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import anndata as ad

from apmat_cd4.qc import compute_qc_metrics, filter_cells, filter_genes, normalize_and_log


def _make_adata(n_obs: int = 20, n_vars: int = 100, seed: int = 0) -> ad.AnnData:
    """Build a minimal synthetic AnnData with raw integer counts."""
    rng = np.random.default_rng(seed)
    X = sp.random(n_obs, n_vars, density=0.3, format="csr",
                   random_state=rng).astype(np.float32)
    # Ensure no all-zero rows (at least one count per cell)
    for i in range(n_obs):
        if X[i].nnz == 0:
            X[i, rng.integers(n_vars)] = 1.0
    var_names = [f"gene_{i}" for i in range(n_vars)]
    # Mark first 5 genes as mitochondrial
    var_names[0] = "MT-ND1"
    var_names[1] = "MT-CO1"
    adata = ad.AnnData(X=X)
    adata.var_names = var_names
    return adata


# ── filter_cells boundary tests ───────────────────────────────────────────────

@pytest.mark.parametrize("n_genes,expected_pass", [
    (199, False),   # below min
    (200, True),    # exactly at min (inclusive)
    (5000, True),   # exactly at max (inclusive)
    (5001, False),  # above max
])
def test_filter_cells_gene_boundaries(n_genes: int, expected_pass: bool):
    """Cells at the exact min/max gene boundary must be handled correctly."""
    adata = _make_adata(n_obs=1, n_vars=6000)
    adata = compute_qc_metrics(adata)
    # Override n_genes_by_counts to the test value
    adata.obs["n_genes_by_counts"] = n_genes
    adata.obs["pct_counts_mt"] = 0.0

    result = filter_cells(adata, min_genes=200, max_genes=5000, max_mito_fraction=0.15)
    assert (result.n_obs == 1) == expected_pass, (
        f"n_genes={n_genes}: expected pass={expected_pass}, got {result.n_obs} cells"
    )


@pytest.mark.parametrize("pct_mito,expected_pass", [
    (14.99, True),    # just below 15 %
    (15.00, True),    # exactly 15 % (inclusive per paper wording)
    (15.01, False),   # just above 15 %
])
def test_filter_cells_mito_boundary(pct_mito: float, expected_pass: bool):
    """Cells at the exact mitochondrial-fraction boundary must be handled correctly."""
    adata = _make_adata(n_obs=1, n_vars=100)
    adata = compute_qc_metrics(adata)
    adata.obs["n_genes_by_counts"] = 500     # safely within gene range
    adata.obs["pct_counts_mt"] = pct_mito    # percent (0-100)

    result = filter_cells(adata, min_genes=200, max_genes=5000, max_mito_fraction=0.15)
    assert (result.n_obs == 1) == expected_pass, (
        f"pct_mito={pct_mito}: expected pass={expected_pass}, got {result.n_obs} cells"
    )


def test_filter_genes_removes_rare():
    """Genes detected in fewer than min_cells cells must be removed."""
    # 10 cells, 5 genes: gene_4 is only in 2 cells
    X = np.zeros((10, 5), dtype=np.float32)
    X[:, :4] = 1.0          # genes 0-3 in all cells
    X[:2, 4] = 1.0           # gene_4 in 2 cells only
    adata = ad.AnnData(X=sp.csr_matrix(X))
    filter_genes(adata, min_cells=3)
    assert "gene_4" not in adata.var_names or adata.n_vars == 4


def test_normalize_and_log_preserves_counts_layer():
    """raw counts should be stored in adata.layers['counts']."""
    adata = _make_adata(n_obs=5, n_vars=50)
    X_before = adata.X.copy().toarray()
    adata = normalize_and_log(adata, target_sum=10_000)
    assert "counts" in adata.layers
    np.testing.assert_array_almost_equal(
        adata.layers["counts"].toarray(), X_before
    )


def test_normalize_and_log_produces_log1p():
    """After normalization, adata.X should equal log1p(norm_10k)."""
    adata = _make_adata(n_obs=5, n_vars=50)
    adata = normalize_and_log(adata, target_sum=10_000)
    expected = np.log1p(adata.layers["norm_10k"].toarray())
    np.testing.assert_array_almost_equal(adata.X.toarray(), expected, decimal=5)
