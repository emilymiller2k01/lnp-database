CREATE TABLE source_datasets (
    dataset_id          TEXT PRIMARY KEY,      -- e.g. 'lnpdb', 'agile_finetune', 'simplescattering_XS0ZP76H'
    dataset_name         TEXT NOT NULL,
    source_url            TEXT,
    local_path            TEXT NOT NULL,       -- e.g. /home/em3g20/lnp/data/LNPDB.csv
    file_format           TEXT,                -- 'csv','tsv','pdf-derived-csv','dat','prm/rtf'
    description            TEXT,
    n_records              INTEGER,
    date_added             DATE DEFAULT CURRENT_DATE
);
CREATE TABLE lipids (
    lipid_id             INTEGER PRIMARY KEY AUTOINCREMENT,
    smiles                TEXT NOT NULL,
    protonated_smiles      TEXT,
    canonical_smiles       TEXT,               -- fill via RDKit Chem.CanonSmiles for reliable de-duplication
    inchi_key               TEXT,               -- also compute via RDKit for cross-dataset matching
    lipid_class             TEXT,               -- 'ionizable','helper','peg','sterol','cationic'
    common_name              TEXT,              -- e.g. 'DOPE', 'DSPC', 'C14-PEG2000', 'Cholesterol'
    lipid_code                TEXT,             -- dataset-specific short code, e.g. '87_O15', '7C1'
    head_group_smiles          TEXT,
    linker_smiles                TEXT,
    tail1_smiles                   TEXT,
    tail2_smiles                    TEXT,
    tail3_smiles                     TEXT,
    tail4_smiles                      TEXT,
    molecular_weight                   REAL,
    logp                                 REAL,
    tpsa                                  REAL,
    source_dataset                         TEXT REFERENCES source_datasets(dataset_id), hbd INTEGER, hba INTEGER, rotatable_bonds INTEGER, n_rings INTEGER, formal_charge INTEGER, standardization_status TEXT,
    UNIQUE (canonical_smiles)
);
CREATE TABLE sqlite_sequence(name,seq);
CREATE INDEX idx_lipids_class ON lipids(lipid_class);
CREATE INDEX idx_lipids_inchikey ON lipids(inchi_key);
CREATE TABLE lipid_structure_files (
    file_id              INTEGER PRIMARY KEY AUTOINCREMENT,
    lipid_id              INTEGER REFERENCES lipids(lipid_id),
    formulation_id          TEXT,              -- LNPDB ties prm/rtf to LNP_ID (formulation), not lipid alone - keep both
    file_type                TEXT,             -- 'prm','rtf','sdf','pdb','mol2'
    local_path                 TEXT NOT NULL,
    generated_by                 TEXT,          -- 'LNPDB','RDKit_ETKDG','CHARMM-GUI', etc.
    source_dataset                  TEXT REFERENCES source_datasets(dataset_id)
);
CREATE TABLE publications (
    publication_id       INTEGER PRIMARY KEY AUTOINCREMENT,
    doi                    TEXT UNIQUE,
    pmid                    TEXT,
    title                     TEXT,
    journal                    TEXT,
    year                         INTEGER,
    authors                       TEXT,
    url                             TEXT
);
CREATE TABLE formulations (
    formulation_id         TEXT PRIMARY KEY,   -- keep as TEXT: source IDs are alphanumeric (e.g. 'AA_2008_F1', 'LNP_0000001')
    source_dataset            TEXT REFERENCES source_datasets(dataset_id),
    publication_id               INTEGER REFERENCES publications(publication_id),

    ionizable_lipid_id              INTEGER REFERENCES lipids(lipid_id),
    helper_lipid_id                    INTEGER REFERENCES lipids(lipid_id),
    peg_lipid_id                         INTEGER REFERENCES lipids(lipid_id),
    sterol_lipid_id                        INTEGER REFERENCES lipids(lipid_id),
    fifth_component_lipid_id                 INTEGER REFERENCES lipids(lipid_id),

    -- mole ratios (most datasets report these; keep as separate numeric columns for easy filtering/joins)
    ionizable_mol_pct                          REAL,
    helper_mol_pct                               REAL,
    sterol_mol_pct                                 REAL,
    peg_mol_pct                                      REAL,
    fifth_component_mol_pct                            REAL,

    -- mass ratios (some datasets, e.g. LNP_ML, report mass instead of/as well as mole)
    ionizable_mass_ratio                                 REAL,
    phospholipid_mass_ratio                                REAL,
    cholesterol_mass_ratio                                   REAL,
    peg_mass_ratio                                             REAL,

    cationic_lipid_to_cargo_wt_ratio                             REAL,
    cationic_lipid_to_cargo_charge_ratio                           REAL,

    mixing_method                                                     TEXT, -- 'microfluidic','handmixed','T-junction', etc.
    aqueous_buffer                                                       TEXT,
    dialysis_buffer                                                        TEXT,
    notes                                                                    TEXT
, np_ratio REAL, lyoprotectant TEXT, lyoprotectant_pct REAL, physical_state TEXT, commit_id TEXT, production_date TEXT, manufacturer TEXT, instrument TEXT, np_class TEXT, np_type TEXT, organic_phase TEXT, total_org_conc_mM REAL, total_aq_conc_mM REAL, payload TEXT, payload_conc_mM REAL, mixing_method_clean TEXT);
CREATE INDEX idx_form_ionizable ON formulations(ionizable_lipid_id);
CREATE INDEX idx_form_pub ON formulations(publication_id);
CREATE TABLE physicochemical_measurements (
    measurement_id         INTEGER PRIMARY KEY AUTOINCREMENT,
    formulation_id            TEXT REFERENCES formulations(formulation_id),
    source_dataset               TEXT REFERENCES source_datasets(dataset_id),
    size_nm                         REAL,
    pdi                               REAL,
    zeta_potential_mv                  REAL,
    encapsulation_efficiency_pct         REAL,
    loading_capacity                       REAL,
    total_flow_rate                          REAL,   -- microfluidics params (TFR/FRR)
    flow_rate_ratio                            REAL,
    chip_type                                    TEXT,
    aqueous_phase                                  TEXT,
    is_synthetic                                     BOOLEAN DEFAULT FALSE,  -- flags SMOTE/GN-augmented rows
    batch_or_replicate_label                           TEXT
, np_ratio REAL, total_lipid_conc_mM REAL, total_lipid_concentration_mM REAL, pka REAL);
CREATE INDEX idx_phys_formulation ON physicochemical_measurements(formulation_id);
CREATE TABLE experiments (
    experiment_id          INTEGER PRIMARY KEY AUTOINCREMENT,
    formulation_id             TEXT REFERENCES formulations(formulation_id),
    source_dataset                TEXT REFERENCES source_datasets(dataset_id),
    publication_id                   INTEGER REFERENCES publications(publication_id),

    cargo_type                         TEXT,      -- 'mRNA','siRNA','sgRNA','pDNA'
    target_gene                          TEXT,     -- e.g. 'FFL','ICAM2','GFP'
    model_type                             TEXT,   -- 'HeLa','A549','C57BL/6 mice', etc.
    delivery_target                          TEXT, -- 'liver','lung','spleen','lung_epithelium'
    route_of_administration                    TEXT,
    dose                                          REAL,
    dose_unit                                       TEXT,
    value_name                                        TEXT,  -- 'log luminescence','% RFP+ cells','indel %'
    value                                               REAL,
    unnormalized_value                                    REAL,
    batch_or_individual_or_barcoded                          TEXT,
    experimenter_id                                             TEXT,
    replicate_label                                               TEXT,
    notes                                                           TEXT
, delivery_target_clean TEXT, model_type_clean TEXT, cargo_class TEXT, cargo_class_computed_at TEXT);
CREATE INDEX idx_exp_formulation ON experiments(formulation_id);
CREATE INDEX idx_exp_target ON experiments(delivery_target);
CREATE TABLE lipid_descriptors_agile (
    lipid_id              INTEGER PRIMARY KEY REFERENCES lipids(lipid_id),
    expt_hela                REAL,
    expt_raw                   REAL,
    descriptors_json              TEXT   -- dump remaining ~400 desc_* columns as JSON rather than 400 SQL columns
);
CREATE TABLE saxs_datasets (
    saxs_dataset_id        TEXT PRIMARY KEY,     -- e.g. 'XS0ZP76H'
    dataset_title              TEXT,
    formulation_id                TEXT REFERENCES formulations(formulation_id),  -- fill in if you can match sample to a known formulation
    experimenter                    TEXT,
    experiment_type                   TEXT,      -- 'HT-SAXS','SEC-SAXS'
    local_dir                           TEXT
);
CREATE TABLE saxs_measurements (
    saxs_dataset_id         TEXT REFERENCES saxs_datasets(saxs_dataset_id),
    sample_file                 TEXT,
    sample_name                    TEXT,
    q                                 REAL,
    intensity                          REAL,
    error                                REAL
    -- Note: this table will be large (millions of rows across all curves).
    -- Consider keeping raw curves as files (as you already have them) and
    -- only loading this table on demand, or storing it in a columnar format
    -- (parquet) instead of SQL if you're doing bulk curve-fitting/ML work.
);
CREATE INDEX idx_saxs_dataset ON saxs_measurements(saxs_dataset_id, sample_name);
CREATE TABLE formulation_crossref (
    formulation_id_a       TEXT REFERENCES formulations(formulation_id),
    formulation_id_b          TEXT REFERENCES formulations(formulation_id),
    match_confidence            TEXT,   -- 'exact_smiles_and_ratio','same_lipid_diff_ratio','manual_review'
    notes                          TEXT,
    PRIMARY KEY (formulation_id_a, formulation_id_b)
);
CREATE TABLE formulation_reagents (
            reagent_id INTEGER PRIMARY KEY AUTOINCREMENT,
            formulation_id TEXT REFERENCES formulations(formulation_id),
            source_dataset TEXT REFERENCES source_datasets(dataset_id),
            phase TEXT,
            slot INTEGER,
            reagent_name TEXT,
            lipid_id INTEGER REFERENCES lipids(lipid_id),
            guessed_lipid_class TEXT,
            concentration_mM REAL
        );
CREATE TABLE swisslipids_crossref (
            lipid_id            INTEGER REFERENCES lipids(lipid_id),
            swisslipids_id       INTEGER REFERENCES lipids(lipid_id),
            inchi_key_match         TEXT,
            match_type                TEXT,   -- 'full_inchikey' or 'skeleton_inchikey'
            swisslipids_common_name     TEXT,
            PRIMARY KEY (lipid_id, swisslipids_id)
        );
CREATE TABLE benchmark_splits (
            experiment_id   INTEGER REFERENCES experiments(experiment_id),
            task            TEXT,   -- 'organ_target' or 'cargo_type'
            label           TEXT,   -- the class value used for stratification
            split           TEXT,   -- 'train', 'val', 'test', 'few_shot'
            group_key       INTEGER, -- ionizable_lipid_id used for grouping
            PRIMARY KEY (experiment_id, task)
        );
CREATE TABLE sgrna_sequences (
    sgrna_id          TEXT PRIMARY KEY,
    target_sequence     TEXT NOT NULL,
    pam                   TEXT,
    target_gene             TEXT,
    publication_id            INTEGER REFERENCES publications(publication_id),
    source_dataset               TEXT REFERENCES source_datasets(dataset_id)
);
CREATE TABLE pcr_primers (
    primer_id         INTEGER PRIMARY KEY AUTOINCREMENT,
    primer_name          TEXT NOT NULL,
    forward_primer          TEXT,
    reverse_primer             TEXT,
    purpose                       TEXT,
    publication_id                  INTEGER REFERENCES publications(publication_id),
    source_dataset                     TEXT REFERENCES source_datasets(dataset_id)
);
CREATE INDEX idx_sgrna_target_gene ON sgrna_sequences(target_gene);
CREATE INDEX idx_primer_name ON pcr_primers(primer_name);
CREATE TABLE sra_runs (
               run_accession           TEXT PRIMARY KEY,
               experiment_accession       TEXT,
               sample_title                   TEXT,
               library_name                       TEXT,
               fastq_ftp                              TEXT,
               fastq_md5                                  TEXT,
               read_count                                     INTEGER,
               base_count                                         INTEGER,
               publication_id                                        INTEGER REFERENCES publications(publication_id),
               source_dataset                                            TEXT REFERENCES source_datasets(dataset_id)
           , bioproject_accession TEXT);
CREATE INDEX idx_sra_runs_experiment ON sra_runs(experiment_accession);
CREATE TABLE sra_run_experiment_link (
    run_accession       TEXT REFERENCES sra_runs(run_accession),
    experiment_id          INTEGER REFERENCES experiments(experiment_id),
    PRIMARY KEY (run_accession, experiment_id)
);
CREATE INDEX idx_sra_bioproject ON sra_runs(bioproject_accession);