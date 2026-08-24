"""
Shared pytest fixtures for the APMAT-CD4 test suite.
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import pytest


@pytest.fixture(scope="session")
def tiny_adata():
    """Tiny synthetic AnnData for use across multiple tests."""
    rng = np.random.default_rng(0)
    n_obs, n_vars = 30, 100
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


@pytest.fixture(scope="session")
def tiny_hashtag_counts():
    """Tiny synthetic hashtag UMI DataFrame."""
    rng = np.random.default_rng(42)
    data = rng.integers(0, 200, size=(20, 3))
    return pd.DataFrame(
        data,
        columns=["HT_AC", "HT_CC", "HT_NEG"],
        index=[f"cell_{i}" for i in range(20)],
    )


@pytest.fixture(scope="session")
def tiny_antigen_counts():
    """Tiny synthetic dextramer UMI DataFrame."""
    rng = np.random.default_rng(7)
    data = rng.integers(0, 100, size=(20, 5))
    return pd.DataFrame(
        data,
        columns=[f"AG{i}" for i in range(5)],
        index=[f"cell_{i}" for i in range(20)],
    )
