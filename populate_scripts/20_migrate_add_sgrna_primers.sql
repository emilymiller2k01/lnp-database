-- =====================================================================
-- 20_migrate_add_sgrna_primers.sql
--
-- Adds two reference tables to the unified LNP database:
--   sgrna_sequences  - sgRNA target sequences + PAM used across datasets
--   pcr_primers      - PCR primer pairs (target-locus, off-target,
--                      inversion-detection, housekeeping) used across datasets
--
-- Run once against your live DB:
--   sqlite3 /home/em3g20/lnp/lnp.db < 20_migrate_add_sgrna_primers.sql
-- =====================================================================

CREATE TABLE IF NOT EXISTS sgrna_sequences (
    sgrna_id          TEXT PRIMARY KEY,      -- 'sgLUC', 'sgPTEN', etc.
    target_sequence     TEXT NOT NULL,
    pam                   TEXT,
    target_gene             TEXT,            -- links to experiments.target_gene
    publication_id            INTEGER REFERENCES publications(publication_id),
    source_dataset               TEXT REFERENCES source_datasets(dataset_id)
);

CREATE TABLE IF NOT EXISTS pcr_primers (
    primer_id         INTEGER PRIMARY KEY AUTOINCREMENT,
    primer_name          TEXT NOT NULL,      -- 'PTEN', 'OT-1', 'Eml4-Alk inversion (1st round)'
    forward_primer          TEXT,
    reverse_primer             TEXT,
    purpose                       TEXT,      -- 'target_locus','off_target','inversion_detection','housekeeping'
    publication_id                  INTEGER REFERENCES publications(publication_id),
    source_dataset                     TEXT REFERENCES source_datasets(dataset_id)
);

CREATE INDEX IF NOT EXISTS idx_sgrna_target_gene ON sgrna_sequences(target_gene);
CREATE INDEX IF NOT EXISTS idx_primer_name ON pcr_primers(primer_name);