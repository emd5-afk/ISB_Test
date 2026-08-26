"""
longitudinal.py — longitudinal / phenotype-evolution analyses (Stage 7).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from typing import Optional


def decompose_peptide_2mers(peptide: str) -> list[str]:
    """Return all overlapping 2-mer amino-acid subsequences of a peptide.

    Duplicate 2-mers are retained (not deduplicated) to reflect multiplicity.

    Parameters
    ----------
    peptide:
        Single-letter amino-acid sequence.

    Returns
    -------
    List of 2-character strings.
    """
    if len(peptide) < 2:
        return []
    return [peptide[i : i + 2] for i in range(len(peptide) - 1)]


def two_mer_spearman_correlation(
    antigen_df: pd.DataFrame,
    expression_col: str = "sct_expression",
    peptide_col: str = "peptide",
    antigen_id_col: str = "antigen_id",
) -> pd.DataFrame:
    """Calculate Spearman correlation between 2-mer presence and SCT expression.

    For each 2-mer, builds a binary (0/1) presence/absence vector across antigens,
    then calculates the Spearman correlation with ``expression_col``.

    Parameters
    ----------
    antigen_df:
        One row per antigen; must have columns *peptide_col*, *expression_col*.
    expression_col:
        Column with the numeric SCT expression value to correlate.
    peptide_col:
        Column with the peptide amino-acid sequence.

    Returns
    -------
    DataFrame with columns: two_mer, spearman_r, pvalue, n, fdr_bh.
    """
    from scipy.stats import spearmanr
    from statsmodels.stats.multitest import multipletests

    # Build 2-mer × antigen presence matrix
    all_2mers: set[str] = set()
    for pep in antigen_df[peptide_col].dropna():
        all_2mers.update(decompose_peptide_2mers(str(pep)))

    records = []
    expr = antigen_df[expression_col].values
    for mer in sorted(all_2mers):
        presence = np.array(
            [1 if mer in str(pep) else 0 for pep in antigen_df[peptide_col]],
            dtype=float,
        )
        if presence.sum() == 0 or presence.sum() == len(presence):
            continue
        r, p = spearmanr(presence, expr, nan_policy="omit")
        records.append({"two_mer": mer, "spearman_r": r, "pvalue": p, "n": len(expr)})

    result = pd.DataFrame(records)
    if len(result) > 0:
        _, fdr, _, _ = multipletests(result["pvalue"], method="fdr_bh")
        result["fdr_bh"] = fdr
    else:
        result["fdr_bh"] = []

    return result.sort_values("fdr_bh")


def phenotype_evolution(
    obs: pd.DataFrame,
    antigen_col: str = "antigen_id",
    timepoint_col: str = "timepoint",
    phenotype_col: str = "phenotype",
    acute_timepoint: str = "AC",
    min_cells_per_antigen: int = 3,
) -> pd.DataFrame:
    """Compute per-antigen phenotype proportions across timepoints.

    At the acute timepoint, excludes antigens with fewer than
    *min_cells_per_antigen* cells (per the paper).

    Parameters
    ----------
    obs:
        Cell metadata with antigen, timepoint, and phenotype columns.

    Returns
    -------
    DataFrame with antigen_id, timepoint, phenotype, count, proportion.
    """
    # Filter antigens with too few cells at acute timepoint
    acute = obs[obs[timepoint_col] == acute_timepoint]
    antigen_ac_counts = acute.groupby(antigen_col).size()
    valid_antigens = antigen_ac_counts[antigen_ac_counts >= min_cells_per_antigen].index
    obs = obs[obs[antigen_col].isin(valid_antigens)].copy()

    # Phenotype proportions per antigen × timepoint
    counts = (
        obs.groupby([antigen_col, timepoint_col, phenotype_col])
        .size()
        .reset_index(name="count")
    )
    totals = (
        obs.groupby([antigen_col, timepoint_col])
        .size()
        .reset_index(name="total")
    )
    merged = counts.merge(totals, on=[antigen_col, timepoint_col])
    merged["proportion"] = merged["count"] / merged["total"]
    return merged
