"""
io.py — loading and writing H5AD, Parquet, and DuckDB objects.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import anndata as ad
import duckdb
import pandas as pd


def load_h5ad(path: str | Path, backed: Optional[str] = None) -> ad.AnnData:
    """Load an AnnData object from an H5AD file.

    Parameters
    ----------
    path:
        Path to the ``.h5ad`` file.
    backed:
        If ``"r"`` or ``"r+"``, open the file in backed mode without loading
        the matrix into memory.
    """
    return ad.read_h5ad(str(path), backed=backed)


def save_h5ad(adata: ad.AnnData, path: str | Path) -> None:
    """Write an AnnData object to an H5AD file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(str(path))


def obs_to_parquet(adata: ad.AnnData, path: str | Path) -> None:
    """Export ``adata.obs`` to a Parquet file for downstream SQL queries."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    adata.obs.to_parquet(str(path), index=True)


def var_to_parquet(adata: ad.AnnData, path: str | Path) -> None:
    """Export ``adata.var`` to a Parquet file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    adata.var.to_parquet(str(path), index=True)


def register_parquet_views(
    con: duckdb.DuckDBPyConnection,
    parquet_paths: dict[str, str | Path],
) -> None:
    """Register Parquet files as DuckDB views.

    Parameters
    ----------
    con:
        Open DuckDB connection.
    parquet_paths:
        Mapping from view name to Parquet file path.
    """
    for view_name, path in parquet_paths.items():
        con.execute(
            f"CREATE OR REPLACE VIEW {view_name} AS SELECT * FROM read_parquet('{path}')"
        )


def open_duckdb(db_path: str | Path = ":memory:") -> duckdb.DuckDBPyConnection:
    """Open (or create) a DuckDB database and return the connection."""
    return duckdb.connect(str(db_path))


def h5ad_inventory(adata: ad.AnnData) -> dict:
    """Return a dictionary summarising the contents of an AnnData object.

    Useful for the Stage 1 audit step.
    """
    import numpy as np

    info: dict = {
        "n_obs": adata.n_obs,
        "n_vars": adata.n_vars,
        "obs_columns": list(adata.obs.columns),
        "var_columns": list(adata.var.columns),
        "obsm_keys": list(adata.obsm.keys()),
        "layers": list(adata.layers.keys()),
        "uns_keys": list(adata.uns.keys()),
        "has_raw": adata.raw is not None,
        "matrix_type": type(adata.X).__name__,
        "is_sparse": hasattr(adata.X, "data"),  # scipy sparse arrays have .data
    }

    # Check for duplicated barcodes
    info["n_duplicated_barcodes"] = int(adata.obs_names.duplicated().sum())

    # Check for NaN in obs
    info["n_obs_na_per_col"] = adata.obs.isna().sum().to_dict()

    # Min/max raw counts if X looks like counts
    try:
        x_min = float(np.min(adata.X.data if info["is_sparse"] else adata.X))
        x_max = float(np.max(adata.X.data if info["is_sparse"] else adata.X))
        info["x_min"] = x_min
        info["x_max"] = x_max
    except Exception:
        pass

    return info


def load_table(path: str | Path) -> pd.DataFrame:
    """Load a TSV or CSV file into a pandas DataFrame based on file extension."""
    path = Path(path)
    sep = "\t" if path.suffix == ".tsv" else ","
    return pd.read_csv(str(path), sep=sep)
