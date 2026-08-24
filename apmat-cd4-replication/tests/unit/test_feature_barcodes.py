"""
tests/unit/test_feature_barcodes.py — unit tests for hashtag and antigen assignment.
"""
import numpy as np
import pandas as pd
import pytest

from apmat_cd4.feature_barcodes import assign_hashtag, assign_antigen


# ── Hashtag tests ─────────────────────────────────────────────────────────────

def _hashtag_counts(rows: list[dict]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    df.index = [f"cell_{i}" for i in range(len(df))]
    return df


def test_hashtag_clear_winner():
    """Cell with a single dominant hashtag should be assigned."""
    counts = _hashtag_counts([{"HT1": 90, "HT2": 5, "HT3": 5}])
    result = assign_hashtag(counts, margin_method="percentage_points", margin_value=0.05)
    assert result.loc["cell_0", "assigned"]
    assert result.loc["cell_0", "top_hashtag"] == "HT1"


def test_hashtag_margin_not_met():
    """When the margin is not met the cell should be unassigned."""
    # top=0.52, second=0.48 → difference=0.04 < 0.05
    counts = _hashtag_counts([{"HT1": 52, "HT2": 48}])
    result = assign_hashtag(counts, margin_method="percentage_points", margin_value=0.05)
    assert not result.loc["cell_0", "assigned"]
    assert result.loc["cell_0", "fail_reason"] == "margin_not_met"


def test_hashtag_no_counts():
    """Cells with zero total hashtag counts should fail with 'no_counts'."""
    counts = _hashtag_counts([{"HT1": 0, "HT2": 0}])
    result = assign_hashtag(counts)
    assert not result.loc["cell_0", "assigned"]
    assert result.loc["cell_0", "fail_reason"] == "no_counts"


def test_hashtag_relative_method():
    """'relative' margin: top/second > 1 + margin_value."""
    # top=0.70, second=0.30 → ratio=2.33 > 1.05 → pass
    counts = _hashtag_counts([{"HT1": 70, "HT2": 30}])
    result = assign_hashtag(counts, margin_method="relative", margin_value=0.05)
    assert result.loc["cell_0", "assigned"]


# ── Antigen / dextramer tests ─────────────────────────────────────────────────

def _antigen_counts(rows: list[dict]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    df.index = [f"cell_{i}" for i in range(len(df))]
    return df


def test_antigen_above_threshold():
    """Cell with top antigen fraction > 0.20 should be assigned."""
    counts = _antigen_counts([{"AG1": 80, "AG2": 10, "AG3": 10}])
    result = assign_antigen(counts, min_top_fraction=0.20)
    assert result.loc["cell_0", "assigned"]
    assert result.loc["cell_0", "top_antigen"] == "AG1"


@pytest.mark.parametrize("counts_dict,expected_pass", [
    # Exactly 20 %: 5 equal antigens, top fraction = 1/5 = 0.20 — strict > threshold fails
    ({"AG1": 1, "AG2": 1, "AG3": 1, "AG4": 1, "AG5": 1}, False),
    # Slightly above 20 %: AG1 has fraction 21/100 > 0.20 → assigned
    ({"AG1": 21, "AG2": 20, "AG3": 20, "AG4": 20, "AG5": 19}, True),
    # Slightly below 20 %: 6 equal antigens, top fraction = 1/6 ≈ 0.167 < 0.20 → unassigned
    ({"AG1": 1, "AG2": 1, "AG3": 1, "AG4": 1, "AG5": 1, "AG6": 1}, False),
])
def test_antigen_threshold_boundary(counts_dict: dict, expected_pass: bool):
    """The 20 % threshold must be a strict greater-than comparison."""
    counts = _antigen_counts([counts_dict])
    result = assign_antigen(counts, min_top_fraction=0.20)
    assert result.loc["cell_0", "assigned"] == expected_pass


def test_antigen_no_dextramer_counts():
    """Cells with zero dextramer UMIs should be unassigned."""
    counts = _antigen_counts([{"AG1": 0, "AG2": 0}])
    result = assign_antigen(counts)
    assert not result.loc["cell_0", "assigned"]
    assert result.loc["cell_0", "fail_reason"] == "no_dextramer_counts"


def test_antigen_entropy_nonnegative():
    """Shannon entropy should be non-negative."""
    counts = _antigen_counts([{"AG1": 50, "AG2": 50}])
    result = assign_antigen(counts)
    assert result.loc["cell_0", "entropy"] >= 0.0
