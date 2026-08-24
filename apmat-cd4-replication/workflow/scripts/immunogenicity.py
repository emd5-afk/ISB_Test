"""
workflow/scripts/immunogenicity.py — Stage 7: immunogenicity scoring.

Reads cell and antigen assignment parquets, builds a minimal antigen-level
summary, and computes the immunogenicity score.
"""
import sys
from pathlib import Path

import pandas as pd
import numpy as np

sys.path.insert(0, str(Path(__file__).parents[3] / "src"))
from apmat_cd4.immunogenicity import score_immunogenicity


def main():
    sm = snakemake  # noqa: F821

    # Load and combine antigen assignments
    dfs = []
    for path in [sm.input.covid_antigens, sm.input.hpv_antigens]:
        df = pd.read_parquet(path)
        dfs.append(df)
    assignments = pd.concat(dfs, ignore_index=True)

    assigned = assignments[assignments["assigned"] == True].copy()  # noqa: E712

    if len(assigned) == 0 or "top_antigen" not in assigned.columns:
        # No real antigen data yet; write an empty placeholder
        placeholder = pd.DataFrame(columns=[
            "antigen_id", "n_reactive_donors", "n_unique_clonotypes_norm",
            "pct_persistent_clonotypes", "pct_expanded_clonotypes", "immunogenicity_score",
        ])
        Path(sm.output.parquet).parent.mkdir(parents=True, exist_ok=True)
        placeholder.to_parquet(sm.output.parquet, index=False)
        return

    # Minimal aggregation (full implementation requires donor and TCR data)
    antigen_summary = (
        assigned.groupby("top_antigen")
        .agg(
            n_reactive_donors=("cell_id", "nunique"),  # placeholder
            n_unique_clonotypes_norm=("top_fraction", "mean"),
            pct_persistent_clonotypes=("top_fraction", lambda x: 50.0),  # unknown
            pct_expanded_clonotypes=("top_fraction", lambda x: 50.0),    # unknown
        )
        .reset_index()
        .rename(columns={"top_antigen": "antigen_id"})
    )

    scored = score_immunogenicity(
        antigen_summary,
        n_bins=sm.params.n_bins,
        tie_breaking=sm.params.tie_breaking,
    )
    Path(sm.output.parquet).parent.mkdir(parents=True, exist_ok=True)
    scored.to_parquet(sm.output.parquet, index=False)


if __name__ == "__main__":
    main()
