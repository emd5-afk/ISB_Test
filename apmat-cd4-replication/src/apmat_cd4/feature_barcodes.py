"""
feature_barcodes.py — hashtag and dextramer/antigen UMI counting and assignment.

Hashtag assignment (Zhang et al. 2026 Methods):
  "The highest hashtag exceeds the second-highest by 5%."
  Interpretation is ambiguous; three variants are implemented for sensitivity analysis.

Antigen assignment:
  top_antigen_fraction = max(dextramer_UMI) / sum(dextramer_UMI)
  assigned = top_antigen_fraction > 0.20
"""
from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd


# ── Hashtag assignment ────────────────────────────────────────────────────────

MarginMethod = Literal["percentage_points", "relative", "ratio_threshold"]


def assign_hashtag(
    counts: pd.DataFrame,
    margin_method: MarginMethod = "percentage_points",
    margin_value: float = 0.05,
) -> pd.DataFrame:
    """Assign a hashtag to each cell based on normalized hashtag counts.

    Parameters
    ----------
    counts:
        DataFrame of shape (n_cells, n_hashtags) containing *raw* UMI counts.
        Index should be cell barcodes.
    margin_method:
        How to interpret "highest exceeds second-highest by 5 %":
        - ``"percentage_points"``: ``top_norm - second_norm > margin_value``
        - ``"relative"``:          ``top_norm / second_norm > 1 + margin_value``
        - ``"ratio_threshold"``:   ``top_norm / total > margin_value``  (e.g. 0.60)
    margin_value:
        Numeric threshold for the chosen method.

    Returns
    -------
    DataFrame with columns:
        cell_id, top_hashtag, top_norm, second_hashtag, second_norm,
        assigned, fail_reason
    """
    totals = counts.sum(axis=1).replace(0, np.nan)
    norm = counts.div(totals, axis=0).fillna(0.0)

    sorted_idx = np.argsort(-norm.values, axis=1)  # descending
    top_col = np.array(norm.columns)[sorted_idx[:, 0]]
    second_col = np.array(norm.columns)[sorted_idx[:, 1]]
    top_val = norm.values[np.arange(len(norm)), sorted_idx[:, 0]]
    second_val = norm.values[np.arange(len(norm)), sorted_idx[:, 1]]

    if margin_method == "percentage_points":
        pass_margin = (top_val - second_val) > margin_value
    elif margin_method == "relative":
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(second_val > 0, top_val / second_val, np.inf)
        pass_margin = ratio > (1.0 + margin_value)
    elif margin_method == "ratio_threshold":
        pass_margin = top_val > margin_value
    else:
        raise ValueError(f"Unknown margin_method: {margin_method!r}")

    no_counts = totals.isna().values
    assigned = pass_margin & ~no_counts
    fail_reason = np.where(no_counts, "no_counts",
                  np.where(~pass_margin, "margin_not_met", None))

    return pd.DataFrame(
        {
            "cell_id": norm.index,
            "top_hashtag": top_col,
            "top_norm": top_val,
            "second_hashtag": second_col,
            "second_norm": second_val,
            "assigned": assigned,
            "fail_reason": fail_reason,
        }
    ).set_index("cell_id")


# ── Antigen / dextramer assignment ────────────────────────────────────────────

def assign_antigen(
    counts: pd.DataFrame,
    min_top_fraction: float = 0.20,
    negative_control_keys: list[str] | None = None,
) -> pd.DataFrame:
    """Assign a dextramer antigen to each cell.

    Parameters
    ----------
    counts:
        DataFrame of shape (n_cells, n_antigens) with raw dextramer UMI counts.
    min_top_fraction:
        Minimum fraction of total dextramer UMIs the top antigen must account
        for. Cells below this threshold are labelled unassigned.  Paper value: 0.20.
    negative_control_keys:
        Column names to exclude from the total when calculating fractions.

    Returns
    -------
    DataFrame with columns:
        cell_id, top_antigen, top_fraction, second_antigen, second_fraction,
        entropy, total_dextramer_umi, assigned, fail_reason
    """
    from scipy.stats import entropy as scipy_entropy

    if negative_control_keys:
        antigen_cols = [c for c in counts.columns if c not in negative_control_keys]
        antigen_counts = counts[antigen_cols]
    else:
        antigen_counts = counts

    totals = antigen_counts.sum(axis=1)
    norm = antigen_counts.div(totals.replace(0, np.nan), axis=0).fillna(0.0)

    sorted_idx = np.argsort(-norm.values, axis=1)
    top_col = np.array(norm.columns)[sorted_idx[:, 0]]
    second_col = np.array(norm.columns)[sorted_idx[:, 1]] if norm.shape[1] > 1 else [""] * len(norm)
    top_val = norm.values[np.arange(len(norm)), sorted_idx[:, 0]]
    second_val = (norm.values[np.arange(len(norm)), sorted_idx[:, 1]]
                  if norm.shape[1] > 1 else np.zeros(len(norm)))

    # Shannon entropy
    ent = np.apply_along_axis(lambda p: float(scipy_entropy(p + 1e-12)), 1, norm.values)

    no_counts = (totals == 0).values
    assigned = (top_val > min_top_fraction) & ~no_counts
    fail_reason = np.where(no_counts, "no_dextramer_counts",
                  np.where(~assigned, "below_threshold", None))

    return pd.DataFrame(
        {
            "cell_id": norm.index,
            "top_antigen": top_col,
            "top_fraction": top_val,
            "second_antigen": second_col,
            "second_fraction": second_val,
            "entropy": ent,
            "total_dextramer_umi": totals.values.astype(int),
            "assigned": assigned,
            "fail_reason": fail_reason,
        }
    ).set_index("cell_id")
