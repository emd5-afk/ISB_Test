"""
tests/unit/test_tcr.py — unit tests for TCR clonotype definition and utilities.
"""
import pandas as pd
import pytest

from apmat_cd4.tcr import define_clonotypes, clonotype_size, persistence_across_timepoints


def _contig_df() -> pd.DataFrame:
    """Minimal synthetic contig table with two clonotypes."""
    return pd.DataFrame(
        {
            "cell_id": ["c1", "c1", "c2", "c2", "c3", "c3"],
            "chain": ["TRA", "TRB", "TRA", "TRB", "TRA", "TRB"],
            "junction_aa": ["CAASDNYAQKLIF", "CASSLGTEAFF",
                            "CAASDNYAQKLIF", "CASSLGTEAFF",
                            "CVVGDRGSALGRLHF", "CASSKPGDSSYEQYF"],
            "v_call": ["TRAV1-2", "TRBV20-1",
                       "TRAV1-2", "TRBV20-1",
                       "TRAV14/DV4", "TRBV7-2"],
            "j_call": ["TRAJ33", "TRBJ1-1",
                       "TRAJ33", "TRBJ1-1",
                       "TRAJ23", "TRBJ2-7"],
            "productive": [True] * 6,
            "duplicate_count": [5, 8, 3, 6, 2, 4],
        }
    )


def test_paired_clonotype_groups_identical_tcrs():
    """Cells c1 and c2 share identical CDR3α + CDR3β + V/J and should be in the same clonotype."""
    df = _contig_df()
    result = define_clonotypes(df, definition="paired_cdr3_aa_vj")
    clone_c1 = result.loc[result["cell_id"] == "c1", "clonotype_id"].iloc[0]
    clone_c2 = result.loc[result["cell_id"] == "c2", "clonotype_id"].iloc[0]
    assert clone_c1 == clone_c2, "c1 and c2 should share a clonotype"


def test_paired_clonotype_separates_distinct_tcrs():
    """Cells c1 and c3 have different TCRs and should be in distinct clonotypes."""
    df = _contig_df()
    result = define_clonotypes(df, definition="paired_cdr3_aa_vj")
    clone_c1 = result.loc[result["cell_id"] == "c1", "clonotype_id"].iloc[0]
    clone_c3 = result.loc[result["cell_id"] == "c3", "clonotype_id"].iloc[0]
    assert clone_c1 != clone_c3, "c1 and c3 should have different clonotypes"


def test_beta_only_clonotype_merges_shared_beta():
    """With beta-only definition, cells sharing only CDR3β should be merged."""
    df = pd.DataFrame(
        {
            "cell_id": ["c1", "c1", "c2", "c2"],
            "chain": ["TRA", "TRB", "TRA", "TRB"],
            "junction_aa": ["DIFF_ALPHA", "SHARED_BETA", "ALSO_DIFF", "SHARED_BETA"],
            "v_call": ["VA1", "VB1", "VA2", "VB1"],
            "j_call": ["JA1", "JB1", "JA2", "JB1"],
            "productive": [True] * 4,
            "duplicate_count": [1] * 4,
        }
    )
    result = define_clonotypes(df, definition="beta_only_cdr3_aa")
    clone_c1 = result.loc[result["cell_id"] == "c1", "clonotype_id"].iloc[0]
    clone_c2 = result.loc[result["cell_id"] == "c2", "clonotype_id"].iloc[0]
    assert clone_c1 == clone_c2


def test_clonotype_size():
    """clonotype_size should return the number of unique cells per clonotype."""
    df = _contig_df()
    df = define_clonotypes(df, definition="paired_cdr3_aa_vj")
    sizes = clonotype_size(df)
    # c1 and c2 share a clonotype → size 2; c3 is unique → size 1
    assert set(sizes["size"].tolist()) == {1, 2}


def test_persistence_across_timepoints():
    """Clonotypes present in ≥ 2 timepoints should be marked persistent."""
    df = pd.DataFrame(
        {
            "clonotype_id": ["clone_1", "clone_1", "clone_2", "clone_2", "clone_3"],
            "timepoint": ["AC", "CC", "AC", "AC", "CC"],
        }
    )
    result = persistence_across_timepoints(df, min_timepoints=2)
    assert result["clone_1"] is True or result["clone_1"] == True  # noqa: E712
    assert result["clone_2"] is False or result["clone_2"] == False  # noqa: E712
    assert result["clone_3"] is False or result["clone_3"] == False  # noqa: E712
