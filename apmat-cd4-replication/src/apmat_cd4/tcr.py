"""
tcr.py — TCR contig standardization, clonotype definition, and repertoire helpers.
"""
from __future__ import annotations

from typing import Optional

import pandas as pd
import numpy as np


def standardize_contigs(
    df: pd.DataFrame,
    productive_only: bool = True,
) -> pd.DataFrame:
    """Standardize TCR contig annotations to AIRR-compatible column names.

    Expects at minimum: cell_id, chain, v_call, d_call, j_call, c_call,
    junction_aa, junction, productive, duplicate_count.

    Parameters
    ----------
    df:
        Raw contig DataFrame (e.g., from Cell Ranger or TRUST4).
    productive_only:
        If True, keep only productive contigs.

    Returns
    -------
    Standardized DataFrame with AIRR column names.
    """
    col_map = {
        # Cell Ranger names → AIRR names
        "barcode": "cell_id",
        "v_gene": "v_call",
        "d_gene": "d_call",
        "j_gene": "j_call",
        "c_gene": "c_call",
        "cdr3": "junction_aa",
        "cdr3_nt": "junction",
        "umis": "duplicate_count",
        "is_cell": "is_cell",
        "productive": "productive",
        "chain": "chain",
    }
    df = df.rename(columns={k: v for k, v in col_map.items() if k in df.columns})

    if productive_only and "productive" in df.columns:
        productive_vals = {"True", "true", True, "T"}
        df = df[df["productive"].isin(productive_vals)].copy()

    return df


def define_clonotypes(
    df: pd.DataFrame,
    definition: str = "paired_cdr3_aa_vj",
) -> pd.DataFrame:
    """Assign a clonotype ID to each cell based on the chosen definition.

    Parameters
    ----------
    df:
        AIRR-standardized contig DataFrame (one row per contig).
    definition:
        ``"paired_cdr3_aa_vj"`` — pair CDR3α + CDR3β amino-acid sequences plus
        V/J gene usage (primary definition from the paper).
        ``"beta_only_cdr3_aa"`` — CDR3β amino-acid sequence only (sensitivity).

    Returns
    -------
    Input DataFrame with an added ``clonotype_id`` column.
    """
    # Pivot to one row per cell
    alpha = df[df["chain"] == "TRA"].groupby("cell_id").first()
    beta = df[df["chain"] == "TRB"].groupby("cell_id").first()

    merged = alpha[["junction_aa", "v_call", "j_call"]].rename(
        columns={"junction_aa": "cdr3_alpha", "v_call": "v_alpha", "j_call": "j_alpha"}
    ).join(
        beta[["junction_aa", "v_call", "j_call"]].rename(
            columns={"junction_aa": "cdr3_beta", "v_call": "v_beta", "j_call": "j_beta"}
        ),
        how="outer",
    ).fillna("")

    if definition == "paired_cdr3_aa_vj":
        key = merged[["cdr3_alpha", "v_alpha", "j_alpha", "cdr3_beta", "v_beta", "j_beta"]].apply(
            lambda r: "|".join(r.values.tolist()), axis=1
        )
    elif definition == "beta_only_cdr3_aa":
        key = merged["cdr3_beta"]
    else:
        raise ValueError(f"Unknown clonotype definition: {definition!r}")

    # Assign integer IDs based on unique keys (stable across runs)
    unique_keys = key[key != ""].unique()
    key_to_id = {k: f"clonotype_{i+1}" for i, k in enumerate(sorted(unique_keys))}
    merged["clonotype_id"] = key.map(key_to_id).fillna("unassigned")

    # Merge back onto contigs
    df = df.merge(merged[["clonotype_id"]], left_on="cell_id", right_index=True, how="left")
    return df


def clonotype_size(df: pd.DataFrame, cell_id_col: str = "cell_id") -> pd.DataFrame:
    """Return a DataFrame with clonotype IDs and their cell count.

    Parameters
    ----------
    df:
        DataFrame with ``clonotype_id`` and ``cell_id`` columns.
    """
    return (
        df[[cell_id_col, "clonotype_id"]]
        .drop_duplicates()
        .groupby("clonotype_id")
        .size()
        .reset_index(name="size")
    )


def persistence_across_timepoints(
    df: pd.DataFrame,
    timepoint_col: str = "timepoint",
    clonotype_col: str = "clonotype_id",
    min_timepoints: int = 2,
) -> pd.Series:
    """Return a boolean Series indicating which clonotypes persist across
    at least *min_timepoints* timepoints.
    """
    n_timepoints = df.groupby(clonotype_col)[timepoint_col].nunique()
    return n_timepoints >= min_timepoints
