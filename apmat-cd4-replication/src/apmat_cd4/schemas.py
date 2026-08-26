"""
schemas.py — Pandera/Pydantic schema definitions for all tabular outputs.
"""
from __future__ import annotations

import pandera as pa
from pandera import Column, DataFrameSchema, Check


# ── samples ─────────────────────────────────────────────────────────────────
samples_schema = DataFrameSchema(
    {
        "sample_id": Column(str, unique=True, nullable=False),
        "cohort": Column(str, Check.isin(["covid", "hpv"]), nullable=False),
        "disease": Column(str, nullable=False),
        "timepoint": Column(str, nullable=False),
        "library_type": Column(str, nullable=True),
        "geo_accession": Column(str, nullable=True),
        "sra_run": Column(str, nullable=True),
    },
    strict=False,
)

# ── donors ────────────────────────────────────────────────────────────────────
donors_schema = DataFrameSchema(
    {
        "donor_id": Column(str, unique=True, nullable=False),
        "cohort": Column(str, nullable=False),
    },
    strict=False,
)

# ── cells ─────────────────────────────────────────────────────────────────────
cells_schema = DataFrameSchema(
    {
        "cell_id": Column(str, unique=True, nullable=False),
        "barcode": Column(str, nullable=False),
        "sample_id": Column(str, nullable=False),
        "n_genes": Column(int, Check.greater_than_or_equal_to(0), nullable=False),
        "n_counts": Column(float, Check.greater_than_or_equal_to(0), nullable=False),
        "pct_mito": Column(
            float, Check.in_range(0.0, 1.0), nullable=False
        ),
        "qc_pass": Column(bool, nullable=False),
    },
    strict=False,
)

# ── feature_counts ───────────────────────────────────────────────────────────
feature_counts_schema = DataFrameSchema(
    {
        "cell_id": Column(str, nullable=False),
        "feature_id": Column(str, nullable=False),
        "umi_count": Column(int, Check.greater_than_or_equal_to(0), nullable=False),
        "norm_abundance": Column(
            float, Check.in_range(0.0, 1.0), nullable=False
        ),
    },
    strict=False,
)

# ── antigen_assignments ───────────────────────────────────────────────────────
antigen_assignments_schema = DataFrameSchema(
    {
        "cell_id": Column(str, nullable=False),
        "top_antigen": Column(str, nullable=True),
        "top_fraction": Column(float, Check.in_range(0.0, 1.0), nullable=False),
        "second_antigen": Column(str, nullable=True),
        "second_fraction": Column(float, Check.in_range(0.0, 1.0), nullable=False),
        "entropy": Column(float, Check.greater_than_or_equal_to(0.0), nullable=False),
        "total_dextramer_umi": Column(int, Check.greater_than_or_equal_to(0), nullable=False),
        "assigned": Column(bool, nullable=False),
        "fail_reason": Column(str, nullable=True),
    },
    strict=False,
)

# ── tcr_contigs ───────────────────────────────────────────────────────────────
tcr_contigs_schema = DataFrameSchema(
    {
        "cell_id": Column(str, nullable=False),
        "contig_id": Column(str, nullable=False),
        "chain": Column(str, Check.isin(["TRA", "TRB"]), nullable=False),
        "v_gene": Column(str, nullable=True),
        "d_gene": Column(str, nullable=True),
        "j_gene": Column(str, nullable=True),
        "c_gene": Column(str, nullable=True),
        "cdr3_nt": Column(str, nullable=True),
        "cdr3_aa": Column(str, nullable=True),
        "productive": Column(bool, nullable=False),
        "umi_count": Column(int, Check.greater_than_or_equal_to(0), nullable=False),
    },
    strict=False,
)

# ── clonotypes ─────────────────────────────────────────────────────────────────
clonotypes_schema = DataFrameSchema(
    {
        "clonotype_id": Column(str, unique=True, nullable=False),
        "cdr3_alpha": Column(str, nullable=True),
        "cdr3_beta": Column(str, nullable=True),
        "v_alpha": Column(str, nullable=True),
        "j_alpha": Column(str, nullable=True),
        "v_beta": Column(str, nullable=True),
        "j_beta": Column(str, nullable=True),
        "size": Column(int, Check.greater_than(0), nullable=False),
    },
    strict=False,
)

# ── immunogenicity ────────────────────────────────────────────────────────────
immunogenicity_schema = DataFrameSchema(
    {
        "antigen_id": Column(str, unique=True, nullable=False),
        "n_reactive_donors": Column(int, Check.greater_than_or_equal_to(0), nullable=False),
        "n_unique_clonotypes_norm": Column(float, Check.greater_than_or_equal_to(0.0), nullable=False),
        "pct_persistent_clonotypes": Column(float, Check.in_range(0.0, 100.0), nullable=False),
        "pct_expanded_clonotypes": Column(float, Check.in_range(0.0, 100.0), nullable=False),
        "immunogenicity_score": Column(
            float, Check.in_range(0.0, 5.0), nullable=False
        ),
    },
    strict=False,
)
