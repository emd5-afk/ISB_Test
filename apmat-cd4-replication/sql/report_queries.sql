-- Replication report queries
-- Run against a DuckDB instance after schema.sql has been applied.

-- Cell counts at each QC step
SELECT 'total' AS step, COUNT(*) AS n_cells FROM cells
UNION ALL
SELECT 'qc_pass', COUNT(*) FROM cells WHERE qc_pass = true;

-- Antigen assignment rates
SELECT
    ROUND(100.0 * SUM(assigned::INT) / COUNT(*), 1) AS pct_assigned,
    COUNT(*) AS n_cells
FROM antigen_assignments;

-- Top antigens by number of assigned cells
SELECT
    top_antigen,
    COUNT(*) AS n_cells,
    AVG(top_fraction) AS mean_fraction
FROM antigen_assignments
WHERE assigned = true
GROUP BY top_antigen
ORDER BY n_cells DESC
LIMIT 20;

-- Immunogenicity score distribution
SELECT
    ROUND(immunogenicity_score, 1) AS score_bin,
    COUNT(*) AS n_antigens
FROM immunogenicity
GROUP BY score_bin
ORDER BY score_bin;
