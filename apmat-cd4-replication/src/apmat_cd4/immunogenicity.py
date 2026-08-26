"""
immunogenicity.py — immunogenicity score calculation (Zhang et al. 2026, Stage 7).

Four components per antigen:
  1. n_reactive_donors         — number of donors responding to the antigen
  2. n_unique_clonotypes_norm  — unique CD4 TCR clonotypes, normalized for donor count
  3. pct_persistent_clonotypes — % unique clonotypes persisting across ≥ 2 timepoints
  4. pct_expanded_clonotypes   — % expanded clonotypes (adjusted for persistent / cross-donor)

Each component is ranked, binned into 0–5 via log2 rank-to-score mapping, and summed.
The exact adjustment/tie/bin rules are UNKNOWN; three variants are implemented.
"""
from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd
from scipy.stats import pearsonr


ScoreVariant = Literal["published_reconstruction", "unadjusted", "sensitivity"]


def _rank_to_score(
    values: pd.Series,
    n_bins: int = 6,
    tie_breaking: str = "average",
) -> pd.Series:
    """Map a numeric series to an integer score in [0, n_bins-1] via rank percentile.

    Parameters
    ----------
    values:
        Numeric series to score.
    n_bins:
        Number of score levels (paper uses 0-5 → 6 bins).
    tie_breaking:
        ``"average"``, ``"first"``, or ``"random"`` (passed to pandas rank).
    """
    ranks = values.rank(method=tie_breaking, pct=True, ascending=True)
    # Bin edges: 0 … n_bins-1
    scores = np.floor(ranks * n_bins).clip(0, n_bins - 1).astype(int)
    return scores


def score_immunogenicity(
    df: pd.DataFrame,
    n_bins: int = 6,
    tie_breaking: str = "average",
    variant: ScoreVariant = "published_reconstruction",
) -> pd.DataFrame:
    """Calculate the immunogenicity score for each antigen.

    Parameters
    ----------
    df:
        DataFrame with columns: antigen_id, n_reactive_donors,
        n_unique_clonotypes_norm, pct_persistent_clonotypes,
        pct_expanded_clonotypes.
    n_bins:
        Number of bins (0 to n_bins-1).  Paper uses 6 (scores 0–5).
    tie_breaking:
        Tie-breaking rule passed to :func:`pandas.Series.rank`.
    variant:
        Which scoring variant to compute.  ``"published_reconstruction"``
        matches the closest interpretation of the paper; ``"unadjusted"``
        averages the four components directly; ``"sensitivity"`` applies
        alternative tie/bin rules.

    Returns
    -------
    Input DataFrame with added score columns.
    """
    df = df.copy()
    components = [
        "n_reactive_donors",
        "n_unique_clonotypes_norm",
        "pct_persistent_clonotypes",
        "pct_expanded_clonotypes",
    ]

    if variant in ("published_reconstruction", "sensitivity"):
        alt_bins = n_bins if variant == "published_reconstruction" else max(n_bins - 1, 2)
        for comp in components:
            df[f"{comp}_score"] = _rank_to_score(df[comp], n_bins=alt_bins,
                                                  tie_breaking=tie_breaking)
        df["immunogenicity_score"] = df[[f"{c}_score" for c in components]].sum(axis=1)
        # Re-scale to [0, 5]
        max_possible = alt_bins * len(components)
        df["immunogenicity_score"] = (
            df["immunogenicity_score"] / max_possible * 5.0
        ).round(2)
    else:  # unadjusted
        # Normalize each component to [0,1] then average, scale to [0,5]
        normed = df[components].apply(lambda s: (s - s.min()) / (s.max() - s.min() + 1e-9))
        df["immunogenicity_score"] = (normed.mean(axis=1) * 5.0).round(2)
        for comp in components:
            df[f"{comp}_score"] = normed[comp].round(4)

    return df


def donor_immunogenicity_score(
    cell_antigen_df: pd.DataFrame,
    antigen_score_col: str = "immunogenicity_score",
    antigen_col: str = "antigen_id",
    donor_col: str = "donor_id",
) -> pd.DataFrame:
    """Calculate per-donor immunogenicity score.

    Formula (paper):
        donor_score = sum(antigen_score × antigen_frequency) / total_response

    Parameters
    ----------
    cell_antigen_df:
        One row per cell; must have donor_id, antigen_id, and antigen immunogenicity
        scores (merged from :func:`score_immunogenicity` output).

    Returns
    -------
    DataFrame with donor_id and donor_immunogenicity_score.
    """
    # antigen frequency per donor = cells for that antigen / total antigen-specific cells for donor
    freq = (
        cell_antigen_df.groupby([donor_col, antigen_col])
        .size()
        .reset_index(name="antigen_cell_count")
    )
    donor_total = (
        cell_antigen_df.groupby(donor_col)
        .size()
        .reset_index(name="total_cells")
    )
    freq = freq.merge(donor_total, on=donor_col)
    freq["antigen_frequency"] = freq["antigen_cell_count"] / freq["total_cells"]

    scores = cell_antigen_df[[antigen_col, antigen_score_col]].drop_duplicates(antigen_col)
    freq = freq.merge(scores, on=antigen_col)
    freq["weighted"] = freq["antigen_frequency"] * freq[antigen_score_col]

    donor_scores = freq.groupby(donor_col)["weighted"].sum().reset_index(
        name="donor_immunogenicity_score"
    )
    return donor_scores


def correlate_with_antibody(
    donor_scores: pd.DataFrame,
    antibody_titers: pd.DataFrame,
    score_col: str = "donor_immunogenicity_score",
    titer_col: str = "rbd_titer",
    donor_col: str = "donor_id",
) -> dict:
    """Calculate two-sided Pearson correlation between donor immunogenicity score
    and RBD antibody titer.

    Returns
    -------
    Dict with keys: r, pvalue, n.
    """
    merged = donor_scores.merge(antibody_titers[[donor_col, titer_col]], on=donor_col)
    r, p = pearsonr(merged[score_col], merged[titer_col])
    return {"r": float(r), "pvalue": float(p), "n": len(merged)}
