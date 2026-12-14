#!/usr/bin/env python3
"""
load_lu2025_spleen_tropic_lnp.py

Loads data extracted from:

    Lu X, Zhu Y, Wei C, Cheng L, Goodier KD, Kong J, Gao X, Yu D, Liu X,
    Long Y, Lin J, Ma J, Su Y, Mao HQ (2025).
    "A multistep platform identifies spleen-tropic lipid nanoparticles for
    in vivo T cell-targeted delivery of gene-editing proteins."
    Sci Adv 11:eady5579. https://doi.org/10.1126/sciadv.ady5579
    (+ its Supplementary Materials PDF, sciadv_ady5579_sm.pdf)

into your unified LNP SQLite database (lnp.db), following the exact same
schema-apply / delete-then-insert / ownership-aware-lipid-upsert pattern
as load_im2024_crispr_cas9_lnp.py. Run it the same way:

    python3 33_load_lu2025_spleen_tropic_lnp.py --db /home/em3g20/lnp/lnp.db

DATA SOURCE -- UPDATED after the user supplied the real full-text PDF
------------------------------------------------------------------------
An earlier version of this script was built from the Supplementary
Materials PDF alone (the main-article PDF first supplied was just a
1-page abstract screenshot) plus a secondary summary for anything only
in the main text, with those secondary-sourced facts flagged MEDIUM
confidence. The user has since supplied the actual 16-page full-text
PDF (sciadv.ady5579.pdf), which was read in full, page by page. Nearly
everything below is now confirmed directly from the primary source and
marked HIGH confidence; the few remaining loose ends are called out
explicitly. Two corrections the full text prompted, vs. the earlier
version of this script:
  - DDAB is "dimethyl-dioctadecylammonium" (C18 tails), NOT
    "didodecyldimethylammonium" (C12) as first guessed -- SMILES fixed.
  - 14PA is described as "...rac-glycero-3-phosphate" (a racemic
    backbone), unlike DOPE/DSPC/18PG which are "sn-glycero" (defined
    stereochemistry) -- the stereocenter marker was removed from 14PA's
    SMILES accordingly.

DATA PROVENANCE / CONFIDENCE NOTES
-------------------------------------
* HIGH confidence (read directly from the full-text PDF and/or the
  Supplementary Materials PDF, both read page by page):
  - The 486-formulation composition library (6 helper lipids -- DOTAP,
    DDAB, DOPE, DSPC, 14PA, 18PG -- around a DLin-MC3-DMA/cholesterol/
    DMG-PEG-2000 core), and that 14PA = 1,2-dimyristoyl-rac-glycero-3-
    phosphate, 18PG = 1-stearoyl-2-oleoyl-sn-glycero-3-phospho-
    (1'-rac-glycerol) (main text, Fig. 1 and Materials).
  - Table S1/S3: the 29 unique lipid-ratio formulations shortlisted for
    in vivo testing (5 DOTAP + 9 unique 18PG + 5 DOPE + 4 14PA + 6 DDAB;
    formulation "48-18PG" and "47-18PG" appear on both the RNP and Cre
    shortlists with identical compositions).
  - Table S2/S4: size, PDI, zeta potential, encapsulation efficiency (EE)
    and in vivo T-cell gene-editing efficiency for those same 29
    formulations -- confirmed by the main text as in vivo (Ai9 mice)
    T-cell results, e.g. F48's "7.8 +/- 0.7% gene-editing efficiency in
    T cells" is stated verbatim and matches Table S2's F48 row exactly.
  - Table S5: the 3 sgRNA sequences (sgAi9, sgCCR5, sgPD1) with PAMs.
  - F48 (helper lipid 18PG) is the confirmed lead RNP formulation
    (zeta -2.07 mV, EE 73.8%, both independently corroborated by the
    main text). The lead Cre formulation is F53 (helper lipid 18PG,
    Table S4 top row, zeta -0.73 mV, EE ~95%) -- NOTE: the paper's own
    Results text calls this formulation "F52" in one sentence and "F53"
    in two other places (including the Fig. 7 caption); this looks like
    an authors' typo in the source paper, not something for me to
    silently resolve -- I've used F53 (matching Table S4 and the
    biodistribution figure) and flagged the discrepancy in that
    formulation's notes.
  - The 50 ug/mouse i.v. protein dose used throughout in vivo work
    (Methods: "administered via intravenous injections at a protein
    dose of 50 ug per mouse").
  - CCR5 knockout: 45%/40% reduction in CD4+ T cells (blood, day 5/10)
    by flow cytometry, PLUS 54%/49% reduction in CCR5 protein levels
    (Western blot, day 10/15) -- both stated explicitly in Results.
  - PD-1 knockout: 70% reduction in CD45+CD3+ T cells and 85% reduction
    in CD3+CD8+ T cells (flow cytometry, day 10), PLUS 60% reduction in
    PD-1 protein levels (Western blot, day 10) -- both explicit.
  - CD8+ T cells were ~61% and ~70% of total edited CD3+ T cells for the
    CCR5 and PD-1 knockouts, respectively (fig. S14, cited in Results).
  - B16-OVA tumor model: 3x10^5 cells s.c. in C57BL/6 mice; mOVA
    (10 ug, i.m., Moderna/SM-102 LNP) on days 4 and 11; treatment
    (sgPD-1 RNP LNP 50 ug i.v., or anti-PD-1 antibody 50 ug i.p., or
    PBS) on days 5 and 12; tumors harvested day 18. Tumor-infiltrating
    lymphocytes: 27.5 +/- 9.0% and 35.3 +/- 11.5% reduction in PD-1
    expression on CD3+ and CD3+CD8+ TILs, respectively, in the RNP-LNP
    group (all explicit numbers, Results + Fig. 5 legend).
  - Biodistribution/uptake pie charts (Fig. 7, A, B, E, F) have exact
    percentages printed on them for both the F48 (RNP) and F53 (Cre)
    LNPs, at 6/24/48 h, by organ and by spleen immune-cell type -- all
    loaded below. The Results text separately gives mean +/- SEM
    versions of the 6 h spleen-uptake numbers (e.g. "48 +/- 7.8% of
    Cy5+ immune cells" were T cells for RNP LNPs at 6 h) -- both the
    single pie-chart reading and the text's mean +/- SEM are loaded,
    tagged distinctly, since they're reported as separate statistics.
  - The Discussion's cargo-swap validation: F53 (Cre's native
    formulation) loaded with RNP instead gave EE ~52%; F48 (RNP's
    native formulation) loaded with Cre instead formed larger,
    polydisperse particles (~6.3 um) -- both explicit numbers.
* NOT included: any bar/box-plot value with no printed number (Fig.
  3A/D, 4B, 6D-F and the corresponding supplementary figures -- these
  have only visually-estimated bar/box heights, so I did not guess pixel
  positions and enter them as if exact). The tumor-growth-curve itself
  (Fig. 5B, a time-series line plot) is kept only as a qualitative note
  ("significantly reduced tumor growth, P < 0.001 by two-way ANOVA")
  with a NULL numeric value, for the same reason.
* Lipid SMILES: the paper gives names/vendors, not SMILES. DLin-MC3-DMA,
  DOTAP, DSPC, cholesterol and DMG-PEG2000 were already added to your
  database by load_im2024_crispr_cas9_lnp.py and are REUSED here via the
  ownership-aware SMILES match (they come back with their existing
  lipid_id, not new rows). DDAB, DOPE, 14PA and 18PG are newly added
  here using standard published structures for these lipids -- not
  copied from the paper (which names them but gives no SMILES) -- worth
  a spot-check, especially DDAB and 14PA per the two corrections above.

Usage:
    python3 load_lu2025_spleen_tropic_lnp.py --db /home/em3g20/lnp/lnp.db
"""

import argparse
import sqlite3
import sys

DATASET_ID = "lu2025_spleen_tropic_lnp"
PUB_DOI = "10.1126/sciadv.ady5579"

# ---------------------------------------------------------------------
# Full schema (identical to load_im2024_crispr_cas9_lnp.py -- kept here
# too so this script also works standalone against a brand-new lnp.db)
# ---------------------------------------------------------------------
SCHEMA_SQL = r"""
CREATE TABLE IF NOT EXISTS source_datasets (
    dataset_id          TEXT PRIMARY KEY,
    dataset_name         TEXT NOT NULL,
    source_url            TEXT,
    local_path            TEXT NOT NULL,
    file_format           TEXT,
    description            TEXT,
    n_records              INTEGER,
    date_added             DATE DEFAULT CURRENT_DATE
);

CREATE TABLE IF NOT EXISTS lipids (
    lipid_id             INTEGER PRIMARY KEY AUTOINCREMENT,
    smiles                TEXT NOT NULL,
    protonated_smiles      TEXT,
    canonical_smiles       TEXT,
    inchi_key               TEXT,
    lipid_class             TEXT,
    common_name              TEXT,
    lipid_code                TEXT,
    head_group_smiles          TEXT,
    linker_smiles                TEXT,
    tail1_smiles                   TEXT,
    tail2_smiles                    TEXT,
    tail3_smiles                     TEXT,
    tail4_smiles                      TEXT,
    molecular_weight                   REAL,
    logp                                 REAL,
    tpsa                                  REAL,
    source_dataset                         TEXT REFERENCES source_datasets(dataset_id),
    UNIQUE (canonical_smiles)
);
CREATE INDEX IF NOT EXISTS idx_lipids_class ON lipids(lipid_class);
CREATE INDEX IF NOT EXISTS idx_lipids_inchikey ON lipids(inchi_key);

CREATE TABLE IF NOT EXISTS lipid_structure_files (
    file_id              INTEGER PRIMARY KEY AUTOINCREMENT,
    lipid_id              INTEGER REFERENCES lipids(lipid_id),
    formulation_id          TEXT,
    file_type                TEXT,
    local_path                 TEXT NOT NULL,
    generated_by                 TEXT,
    source_dataset                  TEXT REFERENCES source_datasets(dataset_id)
);

CREATE TABLE IF NOT EXISTS publications (
    publication_id       INTEGER PRIMARY KEY AUTOINCREMENT,
    doi                    TEXT UNIQUE,
    pmid                    TEXT,
    title                     TEXT,
    journal                    TEXT,
    year                         INTEGER,
    authors                       TEXT,
    url                             TEXT
);

CREATE TABLE IF NOT EXISTS formulations (
    formulation_id         TEXT PRIMARY KEY,
    source_dataset            TEXT REFERENCES source_datasets(dataset_id),
    publication_id               INTEGER REFERENCES publications(publication_id),
    ionizable_lipid_id              INTEGER REFERENCES lipids(lipid_id),
    helper_lipid_id                    INTEGER REFERENCES lipids(lipid_id),
    peg_lipid_id                         INTEGER REFERENCES lipids(lipid_id),
    sterol_lipid_id                        INTEGER REFERENCES lipids(lipid_id),
    fifth_component_lipid_id                 INTEGER REFERENCES lipids(lipid_id),
    ionizable_mol_pct                          REAL,
    helper_mol_pct                               REAL,
    sterol_mol_pct                                 REAL,
    peg_mol_pct                                      REAL,
    fifth_component_mol_pct                            REAL,
    ionizable_mass_ratio                                 REAL,
    phospholipid_mass_ratio                                REAL,
    cholesterol_mass_ratio                                   REAL,
    peg_mass_ratio                                             REAL,
    cationic_lipid_to_cargo_wt_ratio                             REAL,
    cationic_lipid_to_cargo_charge_ratio                           REAL,
    mixing_method                                                     TEXT,
    aqueous_buffer                                                       TEXT,
    dialysis_buffer                                                        TEXT,
    notes                                                                    TEXT
);
CREATE INDEX IF NOT EXISTS idx_form_ionizable ON formulations(ionizable_lipid_id);
CREATE INDEX IF NOT EXISTS idx_form_pub ON formulations(publication_id);

CREATE TABLE IF NOT EXISTS physicochemical_measurements (
    measurement_id         INTEGER PRIMARY KEY AUTOINCREMENT,
    formulation_id            TEXT REFERENCES formulations(formulation_id),
    source_dataset               TEXT REFERENCES source_datasets(dataset_id),
    size_nm                         REAL,
    pdi                               REAL,
    zeta_potential_mv                  REAL,
    encapsulation_efficiency_pct         REAL,
    loading_capacity                       REAL,
    total_flow_rate                          REAL,
    flow_rate_ratio                            REAL,
    chip_type                                    TEXT,
    aqueous_phase                                  TEXT,
    is_synthetic                                     BOOLEAN DEFAULT FALSE,
    batch_or_replicate_label                           TEXT
);
CREATE INDEX IF NOT EXISTS idx_phys_formulation ON physicochemical_measurements(formulation_id);

CREATE TABLE IF NOT EXISTS experiments (
    experiment_id          INTEGER PRIMARY KEY AUTOINCREMENT,
    formulation_id             TEXT REFERENCES formulations(formulation_id),
    source_dataset                TEXT REFERENCES source_datasets(dataset_id),
    publication_id                   INTEGER REFERENCES publications(publication_id),
    cargo_type                         TEXT,
    target_gene                          TEXT,
    model_type                             TEXT,
    delivery_target                          TEXT,
    route_of_administration                    TEXT,
    dose                                          REAL,
    dose_unit                                       TEXT,
    value_name                                        TEXT,
    value                                               REAL,
    unnormalized_value                                    REAL,
    batch_or_individual_or_barcoded                          TEXT,
    experimenter_id                                             TEXT,
    replicate_label                                               TEXT,
    notes                                                           TEXT
);
CREATE INDEX IF NOT EXISTS idx_exp_formulation ON experiments(formulation_id);
CREATE INDEX IF NOT EXISTS idx_exp_target ON experiments(delivery_target);

CREATE TABLE IF NOT EXISTS lipid_descriptors_agile (
    lipid_id              INTEGER PRIMARY KEY REFERENCES lipids(lipid_id),
    expt_hela                REAL,
    expt_raw                   REAL,
    descriptors_json              TEXT
);

CREATE TABLE IF NOT EXISTS saxs_datasets (
    saxs_dataset_id        TEXT PRIMARY KEY,
    dataset_title              TEXT,
    formulation_id                TEXT REFERENCES formulations(formulation_id),
    experimenter                    TEXT,
    experiment_type                   TEXT,
    local_dir                           TEXT
);

CREATE TABLE IF NOT EXISTS saxs_measurements (
    saxs_dataset_id         TEXT REFERENCES saxs_datasets(saxs_dataset_id),
    sample_file                 TEXT,
    sample_name                    TEXT,
    q                                 REAL,
    intensity                          REAL,
    error                                REAL
);
CREATE INDEX IF NOT EXISTS idx_saxs_dataset ON saxs_measurements(saxs_dataset_id, sample_name);

CREATE TABLE IF NOT EXISTS formulation_crossref (
    formulation_id_a       TEXT REFERENCES formulations(formulation_id),
    formulation_id_b          TEXT REFERENCES formulations(formulation_id),
    match_confidence            TEXT,
    notes                          TEXT,
    PRIMARY KEY (formulation_id_a, formulation_id_b)
);

CREATE TABLE IF NOT EXISTS sgrna_sequences (
    sgrna_id          TEXT PRIMARY KEY,
    target_sequence     TEXT NOT NULL,
    pam                   TEXT,
    target_gene             TEXT,
    publication_id            INTEGER REFERENCES publications(publication_id),
    source_dataset               TEXT REFERENCES source_datasets(dataset_id)
);

CREATE TABLE IF NOT EXISTS pcr_primers (
    primer_id         INTEGER PRIMARY KEY AUTOINCREMENT,
    primer_name          TEXT NOT NULL,
    forward_primer          TEXT,
    reverse_primer             TEXT,
    purpose                       TEXT,
    publication_id                  INTEGER REFERENCES publications(publication_id),
    source_dataset                     TEXT REFERENCES source_datasets(dataset_id)
);
CREATE INDEX IF NOT EXISTS idx_sgrna_target_gene ON sgrna_sequences(target_gene);
CREATE INDEX IF NOT EXISTS idx_primer_name ON pcr_primers(primer_name);

CREATE TABLE IF NOT EXISTS sra_runs (
    run_accession        TEXT PRIMARY KEY,
    experiment_accession   TEXT,
    bioproject_accession     TEXT,
    sample_title                TEXT,
    library_name                   TEXT,
    fastq_ftp                        TEXT,
    fastq_md5                          TEXT,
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
"""


def dmg_peg2000_smiles(n=45):
    return "CCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCCCCCCCC)O" + "CC" * n + "OC"


# ---------------------------------------------------------------------
# DATA: source dataset / publication
# ---------------------------------------------------------------------
SOURCE_DATASET = dict(
    dataset_id=DATASET_ID,
    dataset_name="Lu et al. 2025 - Multistep platform identifies spleen-tropic LNPs for T cell RNP/Cre delivery",
    source_url="https://doi.org/10.1126/sciadv.ady5579",
    local_path="/home/em3g20/lnp/data/lu2025_spleen_tropic/",
    file_format="pdf (full text, 16 pages) + pdf (supplementary materials, 28 pages); both manually extracted",
    description=(
        "Science Advances 2025;11:eady5579. Multistep in vitro/in vivo screening "
        "platform (486 LNP compositions varying 6 helper lipids around a "
        "DLin-MC3-DMA/cholesterol/DMG-PEG2000 core) for RNP (Cas9 protein) and "
        "Cre-recombinase-protein delivery, using an Ai9 (loxP-STOP-loxP-tdTomato) "
        "reporter readout. Identifies a spleen-tropic, T-cell-preferential lead "
        "formulation (F48, helper lipid 18PG) and applies it to in vivo CCR5 and "
        "PD-1 knockout in splenic T cells and a B16-OVA tumor immunotherapy model. "
        "Both the full-text and supplementary-materials PDFs were read directly "
        "page by page; see the loader script's docstring for the handful of "
        "remaining caveats (an apparent F52/F53 typo in the paper itself, and "
        "which bar/box-plot figures were deliberately left undigitized)."
    ),
    n_records=None,
)

PUBLICATION = dict(
    doi=PUB_DOI,
    pmid="41124242",
    title=(
        "A multistep platform identifies spleen-tropic lipid nanoparticles for "
        "in vivo T cell-targeted delivery of gene-editing proteins"
    ),
    journal="Science Advances",
    year=2025,
    authors=(
        "Lu X, Zhu Y, Wei C, Cheng L, Goodier KD, Kong J, Gao X, Yu D, Liu X, "
        "Long Y, Lin J, Ma J, Su Y, Mao HQ"
    ),
    url="https://doi.org/10.1126/sciadv.ady5579",
)

# ---------------------------------------------------------------------
# DATA: lipids
# DLin-MC3-DMA, DOTAP, DSPC, cholesterol and DMG-PEG2000 use the exact
# same SMILES as load_im2024_crispr_cas9_lnp.py on purpose, so the
# ownership-aware upsert below finds and reuses those existing rows
# instead of creating duplicates.
# ---------------------------------------------------------------------
LIPIDS = [
    dict(common_name="DLin-MC3-DMA (MC3)", lipid_code="MC3", lipid_class="ionizable",
         smiles="O=C(OC(CCCCCCCC/C=C\C/C=C\CCCCC)CCCCCCCC/C=C\C/C=C\CCCCC)CCCN(C)C",
         note="Ionizable lipid used for the entire 486-formulation library."),
    dict(common_name="DOTAP", lipid_code="DOTAP", lipid_class="cationic",
         smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)[N+](C)(C)C",
         note="One of the 6 helper lipids in the composition library; the DOTAP-I cluster hit was a top in vivo spleen/T-cell candidate (Fig. S7a)."),
    dict(common_name="DSPC", lipid_code="DSPC", lipid_class="helper",
         smiles="CCCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC",
         note="One of the 6 helper lipids screened; did not make the top-15 in vivo shortlist (Tables S1/S3), so no formulation-level composition data for it is loaded here."),
    dict(common_name="Cholesterol", lipid_code="Chol", lipid_class="sterol",
         smiles="CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
         note="Sterol component of all formulations in the library."),
    dict(common_name="DMG-PEG2000", lipid_code="DMG-PEG2000", lipid_class="peg",
         smiles=dmg_peg2000_smiles(45),
         note="PEG-lipid component of all formulations; approximate/representative PEG chain length (n=45), see provenance note."),
    dict(common_name="DDAB", lipid_code="DDAB", lipid_class="cationic",
         smiles="CCCCCCCCCCCCCCCCCC[N+](C)(C)CCCCCCCCCCCCCCCCCC.[Br-]",
         note=(
             "Dimethyl-dioctadecylammonium (bromide), confirmed by name in the "
             "paper's Introduction ('dimethyl-dioctadecylammonium (DDAB)'); C18 "
             "tails -- corrected from an earlier draft that mistakenly used a "
             "C12 (didodecyl) chain. Not listed in the Materials paragraph's "
             "vendor sentence (likely an omission there), but used throughout "
             "the library (Figs. 1, 2, 6; 6 of the top-15 Cre formulations use "
             "it, Table S3)."
         )),
    dict(common_name="DOPE", lipid_code="DOPE", lipid_class="helper",
         smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OC[C@H](COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC",
         note="1,2-dioleoyl-sn-glycero-3-phosphoethanolamine (confirmed by name, Materials); one of the 6 helper lipids (5 of the top-15 RNP formulations use DOPE, Table S1)."),
    dict(common_name="14PA (DMPA)", lipid_code="14PA", lipid_class="helper",
         smiles="CCCCCCCCCCCCCC(=O)OCC(COP(=O)(O)O)OC(=O)CCCCCCCCCCCCC",
         note=(
             "1,2-dimyristoyl-rac-glycero-3-phosphate -- confirmed by name in "
             "the paper's Introduction. Note this is 'rac-glycero' (racemic "
             "backbone), unlike DOPE/DSPC/18PG which are 'sn-glycero' (defined "
             "stereochemistry) -- so no glycerol-backbone stereocenter is set "
             "in this SMILES, unlike the others. 4 of the top-15 Cre "
             "formulations use 14PA (Table S3)."
         )),
    dict(common_name="18PG (SOPG)", lipid_code="18PG", lipid_class="helper",
         smiles="CCCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OCC(O)CO)OC(=O)CCCCCCC/C=C\\CCCCCCCC",
         note=(
             "1-stearoyl-2-oleoyl-sn-glycero-3-phospho-(1'-rac-glycerol) -- "
             "confirmed verbatim in the paper's Introduction (the glycerol "
             "backbone bearing the two acyl tails is 'sn-glycero', i.e. defined "
             "stereochemistry; only the phosphoglycerol head group is racemic, "
             "'1'-rac-glycerol', which is not a stereocenter so isn't specially "
             "marked here). This is the helper lipid in both reported lead "
             "formulations, F48 (RNP) and F53 (Cre)."
         )),
]

# ---------------------------------------------------------------------
# DATA: formulations (Tables S1 + S3, deduplicated by formulation-number
# + helper-lipid; "47-18PG" appears identically on both tables).
# weight ratio (lipid:protein, w/w) -> cationic_lipid_to_cargo_wt_ratio.
# ---------------------------------------------------------------------
def _fid(num, helper):
    return f"Lu2025_F{num}_{helper}"


# (num, helper, Dlin%, helper%, chol%, peg%, weight_ratio, screened_in)
_RAW_FORMULATIONS = [
    (3, "DOTAP", 10.0, 10.0, 79.6, 0.4, 10, "RNP"),
    (11, "DOTAP", 25.0, 25.0, 49.5, 0.5, 10, "RNP"),
    (24, "DOTAP", 72.7, 7.3, 19.9, 0.1, 10, "RNP"),
    (41, "DOTAP", 45.5, 4.5, 49.5, 0.5, 20, "RNP"),
    (77, "DOTAP", 72.7, 7.3, 19.8, 0.2, 30, "RNP"),
    (21, "18PG", 40.0, 40.0, 19.9, 0.1, 10, "RNP"),
    (39, "18PG", 25.0, 25.0, 49.8, 0.2, 20, "RNP"),
    (47, "18PG", 40.0, 40.0, 19.8, 0.2, 20, "RNP+Cre"),
    (48, "18PG", 40.0, 40.0, 19.9, 0.1, 20, "RNP"),
    (74, "18PG", 40.0, 40.0, 19.8, 0.2, 30, "RNP"),
    (12, "DOPE", 25.0, 25.0, 49.8, 0.2, 10, "RNP"),
    (23, "DOPE", 72.7, 7.3, 19.8, 0.2, 10, "RNP"),
    (46, "DOPE", 40.0, 40.0, 18.2, 1.8, 20, "RNP"),
    (48, "DOPE", 40.0, 40.0, 19.9, 0.1, 20, "RNP"),
    (78, "DOPE", 72.7, 7.3, 19.9, 0.1, 30, "RNP"),
    (47, "14PA", 40.0, 40.0, 19.8, 0.2, 20, "Cre"),
    (48, "14PA", 40.0, 40.0, 19.9, 0.1, 20, "Cre"),
    (50, "14PA", 72.7, 7.3, 19.8, 0.2, 20, "Cre"),
    (54, "14PA", 79.2, 0.8, 19.9, 0.1, 20, "Cre"),
    (44, "18PG", 49.5, 0.5, 49.5, 0.5, 20, "Cre"),
    (46, "18PG", 40.0, 40.0, 18.2, 1.8, 20, "Cre"),
    (49, "18PG", 72.7, 7.3, 18.2, 1.8, 20, "Cre"),
    (53, "18PG", 79.2, 0.8, 19.8, 0.2, 20, "Cre"),
    (23, "DDAB", 72.7, 7.3, 19.8, 0.2, 10, "Cre"),
    (45, "DDAB", 49.5, 0.5, 49.8, 0.2, 20, "Cre"),
    (48, "DDAB", 40.0, 40.0, 19.9, 0.1, 30, "Cre"),
    (69, "DDAB", 45.5, 4.5, 49.8, 0.2, 30, "Cre"),
    (78, "DDAB", 72.7, 7.3, 19.9, 0.1, 30, "Cre"),
    (42, "DDAB", 45.5, 4.5, 49.8, 0.2, 20, "Cre"),
]

FORMULATIONS = []
for num, helper, dlin, helperpct, chol, peg, wr, screened in _RAW_FORMULATIONS:
    fid = _fid(num, helper)
    if any(f["formulation_id"] == fid for f in FORMULATIONS):
        continue  # dedupe "47-18PG", which is on both Table S1 and Table S3
    FORMULATIONS.append(dict(
        formulation_id=fid,
        ionizable="MC3", helper=helper, sterol="Chol", peg="DMG-PEG2000",
        ionizable_mol_pct=dlin, helper_mol_pct=helperpct, sterol_mol_pct=chol, peg_mol_pct=peg,
        cationic_lipid_to_cargo_wt_ratio=wr,
        notes=(
            f"Formulation #{num} with helper lipid {helper}, from the 486-compound "
            f"screening library (Supplementary Tables S1/S3, HIGH confidence). "
            f"Screened in vivo with: {screened.replace('+', ' and ')} cargo. "
            + ("This is the paper's confirmed lead RNP formulation (zeta -2.07 mV, "
               "EE 73.8%, 7.8+/-0.7% in vivo T-cell editing -- all independently "
               "corroborated between Table S2 and the main-text Results)."
               if fid == "Lu2025_F48_18PG" else "")
            + ("This is the paper's lead Cre formulation (Table S4 top row, zeta "
               "-0.73 mV, EE ~95%). NOTE: the paper's own Results text calls this "
               "formulation 'F52' in one sentence but 'F53' in two other places "
               "(including the Fig. 7 caption, and the sentence naming F48/F53 as "
               "'the top-performing RNP LNP and Cre LNP') -- this looks like an "
               "authors' typo in the source paper. Used F53 here since it matches "
               "both Table S4 and the biodistribution figure."
               if fid == "Lu2025_F53_18PG" else "")
        ),
    ))

# ---------------------------------------------------------------------
# DATA: physicochemical_measurements + in vivo gene-editing experiments
# (Tables S2 + S4, HIGH confidence)
# ---------------------------------------------------------------------
# (num, helper, size_nm, size_sd, pdi, pdi_sd, zeta_mv, zeta_sd, EE_pct, gene_editing_pct, cargo)
_RAW_RESULTS = [
    (48, "18PG", 237.2, 5.6, 0.17, 0.02, -2.07, 0.36, 73.8, 7.8, "RNP"),
    (41, "DOTAP", 2732.3, 114.9, 0.36, 0.09, 0.05, 0.11, 61.1, 7.0, "RNP"),
    (47, "18PG", 597.2, 33.8, 0.4, 0.05, -0.95, 0.13, 55.6, 4.8, "RNP"),
    (23, "DOPE", 239.5, 4.5, 0.07, 0.07, -1.64, 0.11, 60.4, 4.3, "RNP"),
    (11, "DOTAP", 218.5, 6.4, 0.07, 0.04, 0.72, 0.24, 74.5, 4.2, "RNP"),
    (39, "18PG", 574.3, 40.7, 0.53, 0.12, -1.05, 0.06, 66.5, 4.0, "RNP"),
    (46, "DOPE", 155.6, 5.5, 0.19, 0.05, -1.78, 0.25, 67.2, 3.9, "RNP"),
    (24, "DOTAP", 2325.7, 288.9, 0.59, 0.09, -0.05, 0.79, 63.4, 2.9, "RNP"),
    (21, "18PG", 462.6, 12.5, 0.32, 0.04, -5.75, 0.48, 70.5, 2.5, "RNP"),
    (77, "DOTAP", 1917.3, 92.5, 0.29, 0.1, 0.35, 0.08, 77.8, 2.5, "RNP"),
    (48, "DOPE", 2181.3, 167.0, 0.23, 0.03, -0.47, 0.2, 63.3, 2.1, "RNP"),
    (74, "18PG", 384.4, 3.2, 0.27, 0.08, -0.85, 0.2, 78.6, 2.0, "RNP"),
    (78, "DOPE", 926.4, 61.5, 0.2, 0.07, -1.89, 0.09, 54.4, 1.8, "RNP"),
    (12, "DOPE", 359.8, 6.8, 0.17, 0.04, -1.31, 0.07, 68.9, 1.8, "RNP"),
    (3, "DOTAP", 2526.3, 143.6, 0.33, 0.09, 0.24, 0.17, 71.3, 0.9, "RNP"),
    (53, "18PG", 142.5, 0.4, 0.12, 0.05, -0.73, 0.12, 95.6, 15.3, "Cre"),
    (44, "18PG", 446.4, 76.1, 0.78, 0.17, -0.13, 0.1, 92.6, 10.9, "Cre"),
    (49, "18PG", 160.1, 1.9, 0.16, 0.04, -0.66, 0.13, 93.8, 9.0, "Cre"),
    (47, "18PG", 3802.3, 294.3, 0.32, 0.08, -0.68, 0.01, 97.1, 6.4, "Cre"),
    (46, "18PG", 184.6, 1.0, 0.19, 0.01, -1.92, 0.35, 91.6, 3.9, "Cre"),
    (45, "DDAB", 2363.0, 325.7, 0.35, 0.13, -0.05, 0.09, 77.7, 3.1, "Cre"),
    (48, "DDAB", 263.6, 5.6, 0.12, 0.01, 0.37, 0.11, 92.2, 2.6, "Cre"),
    (23, "DDAB", 190.6, 5.4, 0.04, 0.02, 2.21, 0.07, 74.4, 2.4, "Cre"),
    (48, "14PA", 2091.0, 515.0, 0.51, 0.2, -6.31, 0.29, 95.2, 2.2, "Cre"),
    (47, "14PA", 642.5, 53.7, 0.43, 0.06, -0.67, 0.27, 88.4, 2.2, "Cre"),
    (50, "14PA", 6665.0, 3305.9, 0.61, 0.16, -0.38, 0.18, 94.2, 1.7, "Cre"),
    (54, "14PA", 1961.0, 913.7, 0.93, 0.12, -0.94, 0.22, 92.8, 1.6, "Cre"),
    (69, "DDAB", 2980.7, 464.1, 0.13, 0.17, -0.22, 0.04, 92.5, 1.4, "Cre"),
    (42, "DDAB", 258.4, 21.4, 0.18, 0.02, 0.63, 0.22, 93.8, 0.9, "Cre"),
    (78, "DDAB", 227.4, 3.2, 0.13, 0.03, 0.85, 0.25, 95.9, 0.0, "Cre"),
]

PHYS_MEASUREMENTS = []
EXPERIMENTS = []
IN_VIVO_DOSE = 50.0
IN_VIVO_DOSE_UNIT = "ug/mouse (i.v.)"

for num, helper, size, size_sd, pdi, pdi_sd, zeta, zeta_sd, ee, ge, cargo in _RAW_RESULTS:
    fid = _fid(num, helper)
    cargo_label = "RNP (Cas9 protein + sgAi9 sgRNA)" if cargo == "RNP" else "Cre recombinase protein"
    PHYS_MEASUREMENTS.append(dict(
        formulation_id=fid, size_nm=size, pdi=pdi, zeta_potential_mv=zeta,
        encapsulation_efficiency_pct=ee,
        batch_or_replicate_label=f"{cargo} screen (Table S2/S4)",
    ))
    EXPERIMENTS.append(dict(
        formulation_id=fid, cargo_type=cargo_label, target_gene="Ai9 (Rosa26-CAG-LSL-tdTomato)",
        model_type="Ai9 mice (in vivo, T cells)", route_of_administration="intravenous",
        dose=IN_VIVO_DOSE, dose_unit=IN_VIVO_DOSE_UNIT,
        value_name="gene editing efficiency (% tdTomato+ T cells, in vivo)", value=ge,
        notes=f"Table S{'2' if cargo == 'RNP' else '4'}; formulation #{num}-{helper}.",
    ))

# ---------------------------------------------------------------------
# DATA: in vivo cluster-screen spleen cell-type composition (Fig. S7,
# HIGH confidence -- percentages printed directly on the pie charts)
# ---------------------------------------------------------------------
for cluster, formulation_id, cell_pcts in [
    ("DOTAP I", None, {"T cell": 86.29, "B cells": 5.65, "Myeloid-like cells (CD11b+)": 4.20, "DC-like cells (CD11c+)": 3.86}),
    ("18PG I", None, {"T cell": 80.71, "B cells": 3.83, "Myeloid-like cells (CD11b+)": 4.20, "DC-like cells (CD11c+)": 3.86}),
]:
    for cell_type, pct in cell_pcts.items():
        EXPERIMENTS.append(dict(
            formulation_id=formulation_id, cargo_type="RNP", target_gene="Ai9 (Rosa26-CAG-LSL-tdTomato)",
            model_type="Ai9 mice (in vivo, spleen)", delivery_target="spleen",
            route_of_administration="intravenous",
            value_name=f"%{cell_type} among tdTomato+ (edited) cells in spleen", value=pct,
            batch_or_individual_or_barcoded=cluster,
            notes=(
                f"Fig. S7, cluster '{cluster}' (an in vivo cluster-representative "
                "formulation from the initial 8-cluster screen, Fig. S6 -- not "
                "necessarily the same as the later top-15/lead formulations above; "
                "exact lipid ratio for this specific cluster hit is not given in "
                "the supplementary tables)."
            ),
        ))

# ---------------------------------------------------------------------
# DATA: CCR5 / PD-1 knockout and tumor experiments -- ALL HIGH confidence,
# read directly from the full-text Results/Methods/Figure legends.
# ---------------------------------------------------------------------
LEAD_FORMULATION = "Lu2025_F48_18PG"
LEAD_CRE_FORMULATION = "Lu2025_F53_18PG"

for label, target, model, val, method, extra_note in [
    ("CCR5 KO, CD3+ and CD4+ T cells, blood, day 5", "CCR5", "C57BL/6 mice (blood T cells)", 45.0, "flow cytometry", "2 i.v. doses, day 0 and day 7 (Fig. 4, A and B)."),
    ("CCR5 KO, CD3+ and CD4+ T cells, blood, day 10", "CCR5", "C57BL/6 mice (blood T cells)", 40.0, "flow cytometry", "2 i.v. doses, day 0 and day 7 (Fig. 4, A and B)."),
    ("CCR5 protein level reduction, day 10", "CCR5", "C57BL/6 mice (blood/spleen lymphocytes)", 54.0, "Western blot vs. alpha-tubulin", "vs. PBS group (Fig. 4C)."),
    ("CCR5 protein level reduction, day 15", "CCR5", "C57BL/6 mice (spleen lymphocytes)", 49.0, "Western blot vs. alpha-tubulin", "vs. PBS group (Fig. 4C)."),
    ("PD-1 KO, CD45+CD3+ T cells, spleen, day 10", "PD-1 (Pdcd1)", "C57BL/6 mice (spleen T cells)", 70.0, "flow cytometry", "single i.v. dose, day 14; mice pre-immunized with 10 ug mOVA (SM-102/Moderna LNP) i.m. on day 0 (Fig. 4, D and E)."),
    ("PD-1 KO, CD3+CD8+ T cells, spleen, day 10", "PD-1 (Pdcd1)", "C57BL/6 mice (spleen T cells)", 85.0, "flow cytometry", "single i.v. dose, day 14 (Fig. 4E)."),
    ("PD-1 protein level reduction, day 10", "PD-1 (Pdcd1)", "C57BL/6 mice (spleen lymphocytes)", 60.0, "Western blot vs. alpha-tubulin", "vs. PBS group (Fig. 4F)."),
]:
    EXPERIMENTS.append(dict(
        formulation_id=LEAD_FORMULATION,
        cargo_type=f"RNP (Cas9 protein + sg{target.split()[0]} sgRNA)",
        target_gene=target, model_type=model, route_of_administration="intravenous",
        dose=IN_VIVO_DOSE, dose_unit=IN_VIVO_DOSE_UNIT,
        value_name=f"% reduction vs. untreated/PBS ({method})", value=val,
        batch_or_individual_or_barcoded=label, notes=extra_note,
    ))

# Fraction of edited (target-gene-positive) CD3+ T cells that were CD8+ (fig. S14)
for target, pct in [("CCR5", 61.0), ("PD-1 (Pdcd1)", 70.0)]:
    EXPERIMENTS.append(dict(
        formulation_id=LEAD_FORMULATION, cargo_type=f"RNP (Cas9 protein + sg{target.split()[0]} sgRNA)",
        target_gene=target, model_type="C57BL/6 mice (spleen T cells)",
        value_name="% of edited CD3+ T cells that are CD8+", value=pct,
        notes="fig. S14, cited in Results ('For both CCR5 and PD-1 knockouts, CD8+ T cells accounted for ~61 and ~70%, respectively, of the total edited CD3+ T cells').",
    ))

# B16-OVA tumor immunotherapy model
_TUMOR_MODEL = "B16-OVA melanoma, C57BL/6 mice (3x10^5 cells s.c., day 0)"
_TUMOR_DOSING_NOTE = (
    "mOVA (10 ug mRNA-OVA, SM-102/Moderna LNP, i.m.) on days 4 and 11; "
    "treatment (this sgPD1 RNP LNP at 50 ug i.v., OR anti-PD-1 antibody at "
    "50 ug i.p., OR PBS) on days 5 and 12; tumors harvested day 18 (Fig. 5A)."
)
for label, val, extra in [
    ("TIL PD-1 reduction, CD3+ (mOVA+RNP-LNP vs. mOVA alone)", 27.5, "mean +/- SEM 27.5 +/- 9.0% (Fig. 5C)."),
    ("TIL PD-1 reduction, CD3+CD8+ (mOVA+RNP-LNP vs. mOVA alone)", 35.3, "mean +/- SEM 35.3 +/- 11.5% (Fig. 5C)."),
]:
    EXPERIMENTS.append(dict(
        formulation_id=LEAD_FORMULATION, cargo_type="RNP (Cas9 protein + sgPD1 sgRNA)",
        target_gene="PD-1 (Pdcd1)", model_type=_TUMOR_MODEL, delivery_target="tumor",
        route_of_administration="intravenous", dose=50.0, dose_unit="ug/mouse (i.v., per treatment)",
        value_name="% reduction in PD-1 expression on tumor-infiltrating lymphocytes",
        value=val, batch_or_individual_or_barcoded=label,
        notes=_TUMOR_DOSING_NOTE + " " + extra,
    ))

# Representative flow-cytometry snapshot, %PD-1+ of CD3+CD8+ TILs (Fig. 5D; printed on the plots)
for group, pct in [("mOVA LNP", 88.3), ("mOVA + anti-PD-1 antibody", 92.8), ("mOVA + RNP LNP", 26.1)]:
    EXPERIMENTS.append(dict(
        formulation_id=(LEAD_FORMULATION if group == "mOVA + RNP LNP" else None),
        cargo_type=("RNP (Cas9 protein + sgPD1 sgRNA)" if group == "mOVA + RNP LNP" else None),
        target_gene="PD-1 (Pdcd1)", model_type=_TUMOR_MODEL, delivery_target="tumor",
        value_name="%PD-1+ of CD3+CD8+ tumor-infiltrating lymphocytes (representative sample)",
        value=pct, batch_or_individual_or_barcoded=group,
        notes=_TUMOR_DOSING_NOTE + " Fig. 5D representative flow plot, single sample (not mean+/-SEM).",
    ))

# Tumor growth itself: kept qualitative -- Fig. 5B is a time-series line plot with
# no printed values, only a reported overall statistic (two-way ANOVA).
EXPERIMENTS.append(dict(
    formulation_id=LEAD_FORMULATION, cargo_type="RNP (Cas9 protein + sgPD1 sgRNA)",
    target_gene="PD-1 (Pdcd1)", model_type=_TUMOR_MODEL, delivery_target="tumor",
    route_of_administration="intravenous",
    value_name="tumor growth (qualitative; mOVA+RNP-LNP vs. other groups)", value=None,
    notes=(
        _TUMOR_DOSING_NOTE + " Fig. 5B: mOVA+RNP-LNP group showed significantly "
        "reduced tumor growth vs. the other two groups (two-way ANOVA with "
        "Tukey's test, P < 0.001) -- individual tumor-volume values are only "
        "shown as an unlabeled line plot, so no exact numbers are recorded here."
    ),
))

# ---------------------------------------------------------------------
# DATA: cluster-mode in vivo screen, organ-specific gene editing for the
# two top clusters (main text Results, HIGH confidence, explicit numbers)
# ---------------------------------------------------------------------
for cluster, tcell_pct, hepatocyte_pct, lung_epi_pct in [
    ("DOTAP I", 6.5, 0.2, 0.43),
    ("18PG I", 5.0, 0.02, 0.11),
]:
    for tissue, pct in [
        ("spleen, %tdTom+ of CD45+CD3+ T cells", tcell_pct),
        ("liver, %tdTom+ of hepatocytes", hepatocyte_pct),
        ("lung, %tdTom+ of epithelial cells", lung_epi_pct),
    ]:
        EXPERIMENTS.append(dict(
            formulation_id=None, cargo_type="RNP", target_gene="Ai9 (Rosa26-CAG-LSL-tdTomato)",
            model_type="Ai9 mice (in vivo cluster screen)", delivery_target=tissue.split(",")[0],
            route_of_administration="intravenous", dose=IN_VIVO_DOSE, dose_unit=IN_VIVO_DOSE_UNIT,
            value_name=f"gene editing efficiency ({tissue})", value=pct,
            batch_or_individual_or_barcoded=cluster,
            notes="Results text (8-cluster in vivo screen, Fig. 3A/fig. S6); exact lipid ratio of this cluster-representative pool is not individually reported.",
        ))

# F48 spleen edited-cell-type composition: both the single pie-chart reading
# (Fig. 3C) and the text's mean +/- SEM version are distinct reported stats.
for cell_type, pct, source in [
    ("T cells (CD45+CD3+)", 67.0, "Fig. 3C pie chart (single representative reading)"),
    ("B cells (CD45+CD19+)", 10.0, "Fig. 3C pie chart (single representative reading)"),
    ("Myeloid cells (CD45+CD11b+)", 13.0, "Fig. 3C pie chart (single representative reading)"),
    ("Dendritic cells (CD45+CD11c+)", 10.0, "Fig. 3C pie chart (single representative reading)"),
    ("T cells (CD45+CD3+)", 69.0, "Results text, mean +/- SEM 69 +/- 11%"),
]:
    EXPERIMENTS.append(dict(
        formulation_id=LEAD_FORMULATION, cargo_type="RNP", target_gene="Ai9 (Rosa26-CAG-LSL-tdTomato)",
        model_type="Ai9 mice (in vivo, spleen)", delivery_target="spleen",
        route_of_administration="intravenous", dose=IN_VIVO_DOSE, dose_unit=IN_VIVO_DOSE_UNIT,
        value_name=f"% of tdTomato+ (edited) spleen cells that are {cell_type}", value=pct,
        notes=source,
    ))

# ---------------------------------------------------------------------
# DATA: biodistribution and cellular-uptake pie charts (Fig. 7, HIGH
# confidence -- exact percentages printed on each chart)
# ---------------------------------------------------------------------
_BIODIST_ORGANS = {
    "RNP (F48)": {
        "6h": dict(Liver=57.00, Kidney=13.00, Spleen=8.00, Lung=14.00, Heart=8.00),
        "24h": dict(Liver=60.34, Kidney=15.52, Spleen=6.90, Lung=10.34, Heart=6.90),
        "48h": dict(Liver=61.68, Kidney=14.02, Spleen=7.48, Lung=10.28, Heart=6.54),
    },
    "Cre (F53)": {
        "6h": dict(Liver=76.00, Kidney=15.03, Spleen=2.28, Lung=4.80, Heart=0.90),
        "24h": dict(Liver=74.75, Kidney=13.13, Spleen=4.04, Lung=6.06, Heart=2.02),
        "48h": dict(Liver=79.00, Kidney=10.00, Spleen=4.00, Lung=5.00, Heart=2.00),
    },
}
_SPLEEN_UPTAKE_CELLTYPES = {
    "RNP (F48)": {
        "6h": dict(T_cells=52.00, B_cells=17.00, Myeloid_cells=6.00, Dendritic_cells=25.00),
        "24h": dict(T_cells=34.00, B_cells=12.00, Myeloid_cells=9.00, Dendritic_cells=45.00),
        "48h": dict(T_cells=29.00, B_cells=11.00, Myeloid_cells=10.00, Dendritic_cells=50.00),
    },
    "Cre (F53)": {
        "6h": dict(T_cells=18.00, B_cells=21.27, CD11b_myeloid_like=8.45, CD11c_DC_like=52.28),
        "24h": dict(T_cells=17.40, B_cells=24.22, CD11b_myeloid_like=9.83, CD11c_DC_like=48.65),
        "48h": dict(T_cells=11.93, B_cells=11.51, CD11b_myeloid_like=3.66, CD11c_DC_like=72.90),
    },
}
for cargo, fid in [("RNP (F48)", LEAD_FORMULATION), ("Cre (F53)", LEAD_CRE_FORMULATION)]:
    cargo_label = "RNP (Cas9-loaded, Cy5-DMG-PEG-labeled)" if cargo.startswith("RNP") else "Cre recombinase (Cy5-DMG-PEG-labeled)"
    for timepoint, organs in _BIODIST_ORGANS[cargo].items():
        for organ, pct in organs.items():
            EXPERIMENTS.append(dict(
                formulation_id=fid, cargo_type=cargo_label, delivery_target=organ.lower(),
                route_of_administration="intravenous", dose=IN_VIVO_DOSE, dose_unit=IN_VIVO_DOSE_UNIT,
                value_name=f"% of total radiant efficiency (IVIS biodistribution, {timepoint})", value=pct,
                batch_or_individual_or_barcoded=f"{cargo}, {timepoint}",
                notes="Fig. 7, A and E (pie charts, exact % printed on chart).",
            ))
    for timepoint, cells in _SPLEEN_UPTAKE_CELLTYPES[cargo].items():
        for cell_type, pct in cells.items():
            EXPERIMENTS.append(dict(
                formulation_id=fid, cargo_type=cargo_label, delivery_target="spleen",
                route_of_administration="intravenous", dose=IN_VIVO_DOSE, dose_unit=IN_VIVO_DOSE_UNIT,
                value_name=f"% of Cy5+ spleen immune cells that are {cell_type.replace('_', ' ')} ({timepoint})",
                value=pct, batch_or_individual_or_barcoded=f"{cargo}, {timepoint}",
                notes="Fig. 7, B and F (pie charts, exact % printed on chart).",
            ))

# Results-text mean +/- SEM versions of the 6h spleen-uptake numbers (distinct
# reported statistic from the single pie-chart reading above)
for cargo, fid, cell_type, pct in [
    ("RNP (F48)", LEAD_FORMULATION, "T cells", 48.0),
    ("Cre (F53)", LEAD_CRE_FORMULATION, "B cells", 21.0),
    ("Cre (F53)", LEAD_CRE_FORMULATION, "DC-like (CD11c+) cells", 53.0),
]:
    cargo_label = "RNP (Cas9-loaded, Cy5-DMG-PEG-labeled)" if cargo.startswith("RNP") else "Cre recombinase (Cy5-DMG-PEG-labeled)"
    EXPERIMENTS.append(dict(
        formulation_id=fid, cargo_type=cargo_label, delivery_target="spleen",
        route_of_administration="intravenous", dose=IN_VIVO_DOSE, dose_unit=IN_VIVO_DOSE_UNIT,
        value_name=f"% of Cy5+ spleen immune cells that are {cell_type} (6h, mean+/-SEM)",
        value=pct, notes="Results text mean +/- SEM (Fig. 7, B and C / F and G); distinct statistic from the single pie-chart reading above.",
    ))

# Overall RNP-LNP spleen accumulation across all timepoints (Discussion, explicit)
EXPERIMENTS.append(dict(
    formulation_id=LEAD_FORMULATION, cargo_type="RNP (Cas9-loaded, Cy5-DMG-PEG-labeled)",
    delivery_target="spleen", route_of_administration="intravenous",
    dose=IN_VIVO_DOSE, dose_unit=IN_VIVO_DOSE_UNIT,
    value_name="% of total radiant efficiency in spleen, aggregated across all timepoints",
    value=7.6, notes="Discussion: '7.6 +/- 0.27% localized to the spleen'.",
))

# ---------------------------------------------------------------------
# DATA: cargo-swap cross-validation (Discussion, HIGH confidence)
# ---------------------------------------------------------------------
EXPERIMENTS.append(dict(
    formulation_id=LEAD_CRE_FORMULATION, cargo_type="RNP (Cas9 protein + sgRNA, non-native cargo for this formulation)",
    value_name="encapsulation efficiency (%) -- cargo-swap validation", value=52.0,
    notes="Discussion: RNPs delivered with the F53 LNP formulation (F53's native cargo is Cre) gave EE ~52%, lower than F48's 73.8% with its native RNP cargo.",
))
EXPERIMENTS.append(dict(
    formulation_id=LEAD_FORMULATION, cargo_type="Cre recombinase protein (non-native cargo for this formulation)",
    value_name="particle size (nm) -- cargo-swap validation", value=6300.0,
    notes="Discussion: Cre delivered with the F48 LNP formulation (F48's native cargo is RNP) formed larger, polydisperse particles (~6.3 um), unlike F53's ~200 nm with its native Cre cargo.",
))

# ---------------------------------------------------------------------
# DATA: sgRNA sequences (Table S5, HIGH confidence)
# ---------------------------------------------------------------------
SGRNA_SEQUENCES = [
    dict(sgrna_id="Lu2025_sgAi9", target_sequence="AAGTAAAACCTCTACAAATG", pam="TGG", target_gene="Ai9 (Rosa26-CAG-LSL-tdTomato)"),
    dict(sgrna_id="Lu2025_sgCCR5", target_sequence="TAGACTGAGCTTGCACGATC", pam="AGG", target_gene="CCR5"),
    dict(sgrna_id="Lu2025_sgPD1", target_sequence="GACACACGGCGCAATGACAG", pam="TGG", target_gene="PD-1 (Pdcd1)"),
]


# ---------------------------------------------------------------------
# main() -- identical pattern to load_im2024_crispr_cas9_lnp.py
# ---------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--db", required=True, help="Path to lnp.db, e.g. /home/em3g20/lnp/lnp.db")
    args = ap.parse_args()

    con = sqlite3.connect(args.db)
    con.execute("PRAGMA foreign_keys = ON;")
    cur = con.cursor()

    print(f"Applying schema (CREATE TABLE IF NOT EXISTS) to {args.db} ...")
    cur.executescript(SCHEMA_SQL)

    print("Clearing any previous rows from this dataset (safe re-run) ...")
    cur.execute("DELETE FROM pcr_primers WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM sgrna_sequences WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM experiments WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM physicochemical_measurements WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM formulations WHERE source_dataset = ?", (DATASET_ID,))
    # lipids and source_datasets are NOT deleted -- see the detailed comment
    # in load_im2024_crispr_cas9_lnp.py; the lipid-loading step below is
    # itself idempotent and shares rows across datasets safely.

    cur.execute("SELECT publication_id FROM publications WHERE doi = ?", (PUB_DOI,))
    row = cur.fetchone()
    if row:
        publication_id = row[0]
    else:
        cur.execute(
            "INSERT INTO publications (doi, pmid, title, journal, year, authors, url) "
            "VALUES (:doi, :pmid, :title, :journal, :year, :authors, :url)",
            PUBLICATION,
        )
        publication_id = cur.lastrowid
    print(f"publication_id = {publication_id}")

    n_records = len(LIPIDS) + len(FORMULATIONS) + len(PHYS_MEASUREMENTS) + \
        len(EXPERIMENTS) + len(SGRNA_SEQUENCES)
    SOURCE_DATASET["n_records"] = n_records
    if cur.execute("SELECT 1 FROM source_datasets WHERE dataset_id = ?", (DATASET_ID,)).fetchone():
        cur.execute(
            "UPDATE source_datasets SET dataset_name=:dataset_name, source_url=:source_url, "
            "local_path=:local_path, file_format=:file_format, description=:description, "
            "n_records=:n_records WHERE dataset_id=:dataset_id",
            SOURCE_DATASET,
        )
    else:
        cur.execute(
            "INSERT INTO source_datasets (dataset_id, dataset_name, source_url, local_path, "
            "file_format, description, n_records) VALUES "
            "(:dataset_id, :dataset_name, :source_url, :local_path, :file_format, :description, :n_records)",
            SOURCE_DATASET,
        )

    # --- lipids: ownership-aware upsert (see load_im2024_crispr_cas9_lnp.py for rationale) ---
    lipid_ids = {}
    for l in LIPIDS:
        owned = cur.execute(
            "SELECT lipid_id FROM lipids WHERE source_dataset = ? AND lipid_code = ?",
            (DATASET_ID, l["lipid_code"]),
        ).fetchone()
        if owned:
            lipid_id = owned[0]
            cur.execute(
                "UPDATE lipids SET smiles = ?, canonical_smiles = ?, lipid_class = ?, "
                "common_name = ? WHERE lipid_id = ?",
                (l["smiles"], l["smiles"], l["lipid_class"], l["common_name"], lipid_id),
            )
        else:
            shared = cur.execute(
                "SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (l["smiles"],)
            ).fetchone()
            if shared:
                lipid_id = shared[0]  # reused from another dataset, e.g. paper 1 -- untouched
            else:
                cur.execute(
                    "INSERT INTO lipids (smiles, canonical_smiles, lipid_class, common_name, "
                    "lipid_code, source_dataset) VALUES (?, ?, ?, ?, ?, ?)",
                    (l["smiles"], l["smiles"], l["lipid_class"], l["common_name"], l["lipid_code"], DATASET_ID),
                )
                lipid_id = cur.lastrowid
        lipid_ids[l["lipid_code"]] = lipid_id
    print(f"lipids loaded: {len(lipid_ids)} -> {lipid_ids}")

    # --- formulations ---
    for f in FORMULATIONS:
        cur.execute(
            """INSERT INTO formulations
               (formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                cationic_lipid_to_cargo_wt_ratio, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (
                f["formulation_id"], DATASET_ID, publication_id,
                lipid_ids.get(f.get("ionizable")), lipid_ids.get(f.get("helper")),
                lipid_ids.get(f.get("peg")), lipid_ids.get(f.get("sterol")),
                f.get("ionizable_mol_pct"), f.get("helper_mol_pct"),
                f.get("sterol_mol_pct"), f.get("peg_mol_pct"),
                f.get("cationic_lipid_to_cargo_wt_ratio"), f.get("notes"),
            ),
        )
    print(f"formulations loaded: {len(FORMULATIONS)}")

    # --- physicochemical_measurements ---
    for m in PHYS_MEASUREMENTS:
        cur.execute(
            """INSERT INTO physicochemical_measurements
               (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                encapsulation_efficiency_pct, batch_or_replicate_label)
               VALUES (?, ?, ?, ?, ?, ?, ?)""",
            (m.get("formulation_id"), DATASET_ID, m.get("size_nm"), m.get("pdi"),
             m.get("zeta_potential_mv"), m.get("encapsulation_efficiency_pct"),
             m.get("batch_or_replicate_label")),
        )
    print(f"physicochemical_measurements loaded: {len(PHYS_MEASUREMENTS)}")

    # --- experiments ---
    for e in EXPERIMENTS:
        cur.execute(
            """INSERT INTO experiments
               (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                model_type, delivery_target, route_of_administration, dose, dose_unit,
                value_name, value, batch_or_individual_or_barcoded, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (
                e.get("formulation_id"), DATASET_ID, publication_id, e.get("cargo_type"),
                e.get("target_gene"), e.get("model_type"), e.get("delivery_target"),
                e.get("route_of_administration"), e.get("dose"), e.get("dose_unit"),
                e.get("value_name"), e.get("value"), e.get("batch_or_individual_or_barcoded"),
                e.get("notes"),
            ),
        )
    print(f"experiments loaded: {len(EXPERIMENTS)}")

    # --- sgrna_sequences ---
    for s in SGRNA_SEQUENCES:
        cur.execute(
            "INSERT OR REPLACE INTO sgrna_sequences (sgrna_id, target_sequence, pam, target_gene, "
            "publication_id, source_dataset) VALUES (?, ?, ?, ?, ?, ?)",
            (s["sgrna_id"], s["target_sequence"], s.get("pam"), s["target_gene"], publication_id, DATASET_ID),
        )
    print(f"sgrna_sequences loaded: {len(SGRNA_SEQUENCES)}")

    con.commit()

    print("\nDone. Row counts tagged source_dataset = '%s':" % DATASET_ID)
    for tbl in ["lipids", "formulations", "physicochemical_measurements", "experiments", "sgrna_sequences"]:
        n = cur.execute(f"SELECT COUNT(*) FROM {tbl} WHERE source_dataset = ?", (DATASET_ID,)).fetchone()[0]
        print(f"  {tbl:32s} {n}")
    con.close()


if __name__ == "__main__":
    sys.exit(main())