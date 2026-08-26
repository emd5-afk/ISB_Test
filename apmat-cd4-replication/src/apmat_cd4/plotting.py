"""
plotting.py — figure helpers for the APMAT-CD4 replication.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


_STYLE = "ticks"
_CONTEXT = "paper"


def umap_scatter(
    umap_coords: np.ndarray,
    labels: pd.Series,
    title: str = "UMAP",
    figsize: tuple[float, float] = (6, 5),
    palette: Optional[dict] = None,
    save_path: Optional[str | Path] = None,
) -> plt.Figure:
    """Scatter plot of 2-D UMAP coordinates coloured by a categorical label.

    Parameters
    ----------
    umap_coords:
        (n_cells, 2) array of UMAP coordinates.
    labels:
        Categorical labels, one per cell.
    """
    sns.set_style(_STYLE)
    sns.set_context(_CONTEXT)

    fig, ax = plt.subplots(figsize=figsize)
    df = pd.DataFrame({"UMAP1": umap_coords[:, 0], "UMAP2": umap_coords[:, 1], "label": labels})
    for lab, grp in df.groupby("label"):
        color = palette[lab] if palette and lab in palette else None
        ax.scatter(grp["UMAP1"], grp["UMAP2"], s=4, alpha=0.6, label=lab, color=color)
    ax.set_title(title)
    ax.legend(markerscale=3, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize="small")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    plt.tight_layout()
    if save_path:
        fig.savefig(str(save_path), dpi=150, bbox_inches="tight")
    return fig


def immunogenicity_scatter(
    donor_scores: pd.DataFrame,
    titer_col: str = "rbd_titer",
    score_col: str = "donor_immunogenicity_score",
    donor_col: str = "donor_id",
    correlation: Optional[dict] = None,
    figsize: tuple[float, float] = (5, 4),
    save_path: Optional[str | Path] = None,
) -> plt.Figure:
    """Scatter plot of donor immunogenicity score vs RBD antibody titer
    with a linear regression line and 95 % confidence interval.
    """
    import scipy.stats as stats
    import statsmodels.api as sm

    sns.set_style(_STYLE)
    sns.set_context(_CONTEXT)

    fig, ax = plt.subplots(figsize=figsize)
    ax.scatter(donor_scores[score_col], donor_scores[titer_col], s=40, zorder=3)

    # Regression line with CI
    x = donor_scores[score_col].values
    y = donor_scores[titer_col].values
    X = sm.add_constant(x)
    model = sm.OLS(y, X).fit()
    x_pred = np.linspace(x.min(), x.max(), 100)
    X_pred = sm.add_constant(x_pred)
    pred = model.get_prediction(X_pred)
    frame = pred.summary_frame(alpha=0.05)
    ax.plot(x_pred, frame["mean"], color="steelblue")
    ax.fill_between(x_pred, frame["mean_ci_lower"], frame["mean_ci_upper"],
                    alpha=0.2, color="steelblue")

    if correlation:
        ax.annotate(
            f"r = {correlation['r']:.2f}, p = {correlation['pvalue']:.3f}",
            xy=(0.05, 0.92), xycoords="axes fraction", fontsize=9,
        )
    ax.set_xlabel("Donor immunogenicity score")
    ax.set_ylabel("RBD antibody titer (log)")
    ax.set_title("Donor immunogenicity vs RBD titer")
    plt.tight_layout()
    if save_path:
        fig.savefig(str(save_path), dpi=150, bbox_inches="tight")
    return fig
