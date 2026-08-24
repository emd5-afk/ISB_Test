"""
phenotypes.py — gene-signature scoring and phenotype annotation.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import yaml


def load_signatures(path: str | Path) -> dict[str, list[str]]:
    """Load phenotype marker gene sets from a YAML file.

    Returns
    -------
    Dict mapping phenotype name to list of marker genes.
    """
    with open(path) as fh:
        raw = yaml.safe_load(fh)
    return {name: entry["markers"] for name, entry in raw.items()}


def score_signatures(
    adata: ad.AnnData,
    signatures: dict[str, list[str]],
    score_suffix: str = "_score",
) -> ad.AnnData:
    """Score each phenotype gene signature using Scanpy's ``score_genes``.

    Adds one column per signature to ``adata.obs`` using Scanpy's
    expression-score method (Tirosh et al. 2016).

    Parameters
    ----------
    adata:
        Normalized and log-transformed AnnData.
    signatures:
        Dict mapping phenotype name to marker gene list.
    score_suffix:
        Suffix appended to phenotype name to form the obs column name.
    """
    for name, genes in signatures.items():
        present = [g for g in genes if g in adata.var_names]
        if not present:
            import warnings
            warnings.warn(f"No genes found for signature '{name}'; skipping.")
            continue
        sc.tl.score_genes(adata, gene_list=present, score_name=f"{name}{score_suffix}")
    return adata


def assign_phenotype(
    obs: pd.DataFrame,
    signatures: list[str],
    score_suffix: str = "_score",
    unassigned_label: str = "unassigned",
) -> pd.Series:
    """Assign each cell to the phenotype with the highest signature score.

    Parameters
    ----------
    obs:
        Cell metadata DataFrame containing score columns.
    signatures:
        List of phenotype names (column names without suffix).
    score_suffix:
        Suffix used to look up score columns.

    Returns
    -------
    Series of phenotype labels indexed like *obs*.
    """
    score_cols = [f"{s}{score_suffix}" for s in signatures if f"{s}{score_suffix}" in obs.columns]
    if not score_cols:
        return pd.Series(unassigned_label, index=obs.index)
    scores = obs[score_cols]
    labels = scores.idxmax(axis=1).str.replace(score_suffix, "", regex=False)
    # Mark cells where all scores are negative as unassigned
    all_neg = (scores <= 0).all(axis=1)
    labels[all_neg] = unassigned_label
    return labels


def phenotype_proportion(
    obs: pd.DataFrame,
    group_col: str,
    phenotype_col: str = "phenotype",
) -> pd.DataFrame:
    """Calculate phenotype proportions within each group.

    Returns a DataFrame with one row per (group, phenotype) pair and
    columns ``count`` and ``proportion``.
    """
    counts = obs.groupby([group_col, phenotype_col]).size().reset_index(name="count")
    totals = obs.groupby(group_col).size().reset_index(name="total")
    merged = counts.merge(totals, on=group_col)
    merged["proportion"] = merged["count"] / merged["total"]
    return merged
