-- DuckDB schema for APMAT-CD4 replication tables.
-- Run: duckdb apmat_cd4.duckdb < sql/schema.sql

-- ── Register Parquet views ────────────────────────────────────────────────────
CREATE OR REPLACE VIEW cells AS
    SELECT * FROM read_parquet('results/tables/cells_*.parquet');

CREATE OR REPLACE VIEW antigen_assignments AS
    SELECT * FROM read_parquet('results/tables/antigen_assignments_*.parquet');

CREATE OR REPLACE VIEW immunogenicity AS
    SELECT * FROM read_parquet('results/tables/immunogenicity.parquet');

-- ── Derived summary views ─────────────────────────────────────────────────────
CREATE OR REPLACE VIEW qc_summary AS
    SELECT
        COUNT(*)                                           AS n_cells,
        AVG(n_genes_by_counts)                             AS mean_genes,
        MEDIAN(n_genes_by_counts)                          AS median_genes,
        AVG(pct_counts_mt)                                 AS mean_pct_mito,
        COUNT(*) FILTER (WHERE qc_pass = true)             AS n_qc_pass
    FROM cells;

CREATE OR REPLACE VIEW antigen_assignment_summary AS
    SELECT
        assigned,
        fail_reason,
        COUNT(*) AS n_cells,
        AVG(top_fraction) AS mean_top_fraction
    FROM antigen_assignments
    GROUP BY assigned, fail_reason
    ORDER BY n_cells DESC;
