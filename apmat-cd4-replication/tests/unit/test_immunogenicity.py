"""
tests/unit/test_immunogenicity.py — unit tests for immunogenicity scoring.
"""
import numpy as np
import pandas as pd
import pytest

from apmat_cd4.immunogenicity import (
    score_immunogenicity,
    donor_immunogenicity_score,
)
from apmat_cd4.longitudinal import decompose_peptide_2mers


# ── 2-mer decomposition ───────────────────────────────────────────────────────

def test_2mer_normal():
    assert decompose_peptide_2mers("ABCD") == ["AB", "BC", "CD"]


def test_2mer_single_char():
    assert decompose_peptide_2mers("A") == []


def test_2mer_two_chars():
    assert decompose_peptide_2mers("AB") == ["AB"]


def test_2mer_empty():
    assert decompose_peptide_2mers("") == []


def test_2mer_preserves_duplicates():
    """Duplicate 2-mers should be retained."""
    result = decompose_peptide_2mers("AAA")
    assert result == ["AA", "AA"]


# ── Immunogenicity scoring ─────────────────────────────────────────────────────

def _antigen_df() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "antigen_id": ["ag1", "ag2", "ag3", "ag4", "ag5"],
            "n_reactive_donors": [5, 3, 1, 4, 2],
            "n_unique_clonotypes_norm": [10.0, 6.0, 2.0, 8.0, 4.0],
            "pct_persistent_clonotypes": [60.0, 40.0, 10.0, 50.0, 20.0],
            "pct_expanded_clonotypes": [70.0, 45.0, 15.0, 55.0, 25.0],
        }
    )


def test_score_immunogenicity_range():
    """All immunogenicity scores should be in [0, 5]."""
    df = _antigen_df()
    scored = score_immunogenicity(df)
    assert scored["immunogenicity_score"].between(0.0, 5.0).all()


def test_score_immunogenicity_unadjusted_variant():
    scored = score_immunogenicity(_antigen_df(), variant="unadjusted")
    assert scored["immunogenicity_score"].between(0.0, 5.0).all()


def test_score_immunogenicity_sensitivity_variant():
    scored = score_immunogenicity(_antigen_df(), variant="sensitivity")
    assert scored["immunogenicity_score"].between(0.0, 5.0).all()


def test_score_immunogenicity_top_antigen_highest():
    """The antigen with highest values on all components should have the highest score."""
    df = _antigen_df()
    scored = score_immunogenicity(df)
    top = scored.loc[scored["immunogenicity_score"].idxmax(), "antigen_id"]
    assert top == "ag1"


# ── Donor immunogenicity score ────────────────────────────────────────────────

def test_donor_immunogenicity_score_weighted():
    """Weighted donor score should be a sum of (frequency × antigen score) / total."""
    cell_antigen = pd.DataFrame(
        {
            "cell_id": [f"c{i}" for i in range(6)],
            "donor_id": ["d1"] * 6,
            "antigen_id": ["ag1", "ag1", "ag1", "ag2", "ag2", "ag2"],
            "immunogenicity_score": [4.0, 4.0, 4.0, 2.0, 2.0, 2.0],
        }
    )
    result = donor_immunogenicity_score(cell_antigen)
    # 3 cells for ag1 (freq=0.5, score=4) + 3 for ag2 (freq=0.5, score=2)
    # weighted = 0.5*4 + 0.5*2 = 3.0
    assert abs(result.loc[result["donor_id"] == "d1", "donor_immunogenicity_score"].iloc[0] - 3.0) < 1e-6
