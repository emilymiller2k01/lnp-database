-- =====================================================================
-- Migration: SRA run metadata table
-- The base schema has nowhere to store raw sequencing-run bookkeeping
-- (run accessions, FTP paths, md5s, read/base counts). This adds one
-- table for that, plus a join table linking a run to the experiment(s)
-- it supports, since a single amplicon-seq run can back multiple
-- editing-efficiency measurements (e.g. multiple sgRNA doses pooled
-- into one library, or vice versa).
-- =====================================================================

CREATE TABLE IF NOT EXISTS sra_runs (
    run_accession        TEXT PRIMARY KEY,      -- e.g. 'SRR30488877'
    experiment_accession   TEXT,                -- e.g. 'SRX25913881'
    bioproject_accession     TEXT,              -- e.g. 'PRJNA1154610'
    sample_title                TEXT,           -- e.g. 'Fig3de'
    library_name                   TEXT,        -- e.g. 'Fig3de_EMX1a_PsCas9v2_5x3e-6_1'
    fastq_ftp                        TEXT,      -- semicolon-separated FTP paths, as ENA reports them
    fastq_md5                          TEXT,    -- semicolon-separated md5s, same order as fastq_ftp
    read_count                           INTEGER,
    base_count                             INTEGER,
    publication_id                           INTEGER REFERENCES publications(publication_id),
    source_dataset                             TEXT REFERENCES source_datasets(dataset_id)
);
CREATE INDEX IF NOT EXISTS idx_sra_bioproject ON sra_runs(bioproject_accession);

CREATE TABLE IF NOT EXISTS sra_run_experiment_link (
    run_accession       TEXT REFERENCES sra_runs(run_accession),
    experiment_id          INTEGER REFERENCES experiments(experiment_id),
    PRIMARY KEY (run_accession, experiment_id)
);