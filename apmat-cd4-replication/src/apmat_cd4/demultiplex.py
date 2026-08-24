"""
demultiplex.py — donor and timepoint demultiplexing helpers.
"""
from __future__ import annotations

import pandas as pd
import numpy as np


def call_singlets(
    vireo_df: pd.DataFrame,
    prob_singlet_col: str = "prob_singlet",
    donor_id_col: str = "donor_id",
    singlet_threshold: float = 0.9,
) -> pd.DataFrame:
    """Annotate cells as singlet/doublet/unassigned based on Vireo output.

    Parameters
    ----------
    vireo_df:
        DataFrame with at least a posterior probability column and a donor ID column.
    prob_singlet_col:
        Column containing the posterior probability of being a singlet.
    donor_id_col:
        Column containing the best-donor assignment.
    singlet_threshold:
        Minimum posterior probability to call a cell as a singlet.

    Returns
    -------
    DataFrame with added ``assignment`` column.
    """
    df = vireo_df.copy()
    df["assignment"] = "unassigned"
    df.loc[df[prob_singlet_col] >= singlet_threshold, "assignment"] = "singlet"
    df.loc[df[donor_id_col] == "doublet", "assignment"] = "doublet"
    return df


def merge_donor_assignments(
    obs: pd.DataFrame,
    donor_df: pd.DataFrame,
    cell_id_col: str = "cell_id",
) -> pd.DataFrame:
    """Left-join donor assignments onto a cell metadata DataFrame.

    Parameters
    ----------
    obs:
        Cell metadata DataFrame (e.g. ``adata.obs``).
    donor_df:
        Donor-assignment DataFrame with at minimum a ``cell_id`` and ``donor_id`` column.
    cell_id_col:
        Column used to join.

    Returns
    -------
    obs with donor assignments added.
    """
    return obs.merge(donor_df, on=cell_id_col, how="left")
