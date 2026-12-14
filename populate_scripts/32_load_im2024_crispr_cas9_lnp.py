#!/usr/bin/env python3
"""
load_im2024_crispr_cas9_lnp.py

Loads data extracted from:

    Im SH, Jang M, Park JH, Chung HJ (2024).
    "Finely tuned ionizable lipid nanoparticles for CRISPR/Cas9
    ribonucleoprotein delivery and gene editing."
    J Nanobiotechnology 22:175. https://doi.org/10.1186/s12951-024-02427-2
    (+ its supplementary file, MOESM1_ESM.docx)

into your unified LNP SQLite database (lnp.db), using the schema you
provided (source_datasets, lipids, publications, formulations,
physicochemical_measurements, experiments, sgrna_sequences, pcr_primers, ...).

WHAT THIS SCRIPT DOES
----------------------
1. Runs your full CREATE TABLE ... IF NOT EXISTS schema, so it is safe to
   point this at a brand-new empty lnp.db as well as an existing one.
2. Deletes any rows previously loaded from this dataset (source_dataset =
   'im2024_crispr_cas9_lnp'), so the script is idempotent -- you can re-run
   it safely after editing the data below.
3. Inserts: 1 source_datasets row, 1 publications row, 7 lipids, ~20
   formulations, ~20 physicochemical_measurements, ~30 experiments,
   13 sgrna_sequences, 50 pcr_primers.

HOW TO USE THIS AS A TEMPLATE FOR YOUR OTHER PAPERS/DATASETS
--------------------------------------------------------------
This script is deliberately written as plain, explicit Python lists of
dicts (see the DATA section below) rather than a generic parser, because
most of what's valuable in a paper like this is buried in figure text,
image tables and Methods prose -- there's no reliable way to auto-parse
that. The pattern to copy for your next dataset is:
    a. pick a unique dataset_id / formulation_id prefix
    b. fill in the lists below (lipids -> formulations -> measurements/
       experiments -> sgrna/primers)
    c. run this script (or a copy of it) against lnp.db
    d. the DELETE-then-INSERT block at the top of main() makes re-runs safe

DATA PROVENANCE / CONFIDENCE NOTES (read before trusting exact numbers)
-------------------------------------------------------------------------
* HIGH confidence, verbatim from the paper's text/Methods, or from
  clean, high-resolution supplementary tables (Table S1, Table S2,
  Figure S10C): all sgRNA sequences, all PCR primers, lipid molar-ratio
  formula, N/P ratios tested, all pH values tested, all percentages
  that are stated as sentences in Results (e.g. "56.3% and 75.3% for
  Cas9 and sgRNA"), and all percentages printed directly as numeric
  labels on a figure panel (e.g. Fig. 6C flow-cytometry gate labels).
* MEDIUM confidence: the two crRNA sequences transcribed from small,
  colour-coded inline diagrams (Fig. 3E for the EGFR/L858R surrogate
  reporter target, Fig. 4C for the IL-10 sgRNA-5 target) -- these are
  NOT from the clean Table S1/S2/Fig.S10C renders, so I'd recommend a
  quick visual spot-check against the PDF before relying on them for,
  e.g., ordering a physical oligo.
* NOT included (bar-chart-only values with no printed number): the
  full pH-titration dose-response curve (Fig. 3F, all but the two
  endpoints), the full 12-condition MC3xDSPC grid (Fig. 4A, all but
  the two conditions stated in text), the full N/P dose-response
  (Fig. 4B), the per-cell-line x per-sgRNA indel matrix (Fig. S11),
  and the exact per-site off-target indel percentages (Fig. 4I; the
  text only states "3 of 13 sites, at low efficiency >1.5%"). If you
  want these, they need to be digitized from the figure images
  (e.g. with WebPlotDigitizer) -- I did not want to guess pixel
  heights and enter them as if they were exact reported values.
* Lipid SMILES: the paper gives systematic/IUPAC-style names for the
  ionizable lipids and named suppliers for the rest (MedKoo, Avanti),
  but never gives SMILES strings. The SMILES below are the standard,
  widely-published structures for these well-known commercial lipids
  (MC3/DLin-MC3-DMA, ALC-0315, SM-102, DOTAP, DSPC, cholesterol), added
  from general chemistry knowledge / public chemical databases, NOT
  copied from this paper. DMG-PEG2000 is a polydisperse polymer, so its
  SMILES uses an approximate/representative PEG chain length (n=45,
  matching an average MW of ~2000). Please spot-check these against
  PubChem/ChemDraw before using them for QSAR/ML work.

Usage:
    python3 load_im2024_crispr_cas9_lnp.py --db /home/em3g20/lnp/lnp.db
"""

import argparse
import sqlite3
import sys

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors
    RDLogger.DisableLog("rdApp.*")
    HAVE_RDKIT = True
except ImportError:  # pragma: no cover
    HAVE_RDKIT = False


def canonicalize(smiles):
    """Return (canonical_smiles, inchi_key, mw, logp, tpsa) for a SMILES.

    Uses plain Chem.MolToSmiles / Chem.MolToInchiKey, which is the convention
    the rest of this database was built with (see
    01_populate_lnp_ml.py:canonicalize) -- so the values produced here compare
    equal to the ones already stored.

    Raises ValueError if the SMILES will not parse. The SMILES in this file are
    curated constants, so a parse failure is a typo in the file, not a data
    condition to be absorbed silently.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit cannot parse SMILES {smiles!r}")
    return (Chem.MolToSmiles(mol), Chem.MolToInchiKey(mol),
            Descriptors.MolWt(mol), Descriptors.MolLogP(mol), Descriptors.TPSA(mol))

DATASET_ID = "im2024_crispr_cas9_lnp"
PUB_DOI = "10.1186/s12951-024-02427-2"

# ---------------------------------------------------------------------
# Full schema (your unified LNP schema, verbatim, all IF NOT EXISTS /
# CREATE TABLE so this is safe against a fresh or an existing lnp.db)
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

# ---------------------------------------------------------------------
# Helper: build an approximate DMG-PEG2000 SMILES (polydisperse polymer;
# n=45 ethylene-oxide repeats ~ average MW 2000 for the PEG portion)
# ---------------------------------------------------------------------
def dmg_peg2000_smiles(n=45):
    peg_chain = "CO" * n  # -CH2CH2O- repeat, capped below
    return (
        "CCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCCCCCCCC)O"
        + "CC" * n
        + "OC"
    )


# ---------------------------------------------------------------------
# DATA: source dataset / publication
# ---------------------------------------------------------------------
SOURCE_DATASET = dict(
    dataset_id=DATASET_ID,
    dataset_name="Im et al. 2024 - Finely tuned ionizable LNPs for CRISPR/Cas9 RNP delivery",
    source_url="https://doi.org/10.1186/s12951-024-02427-2",
    local_path="/home/em3g20/lnp/data/im2024_crispr_cas9/",
    file_format="pdf+docx (manually extracted)",
    description=(
        "Journal of Nanobiotechnology 2024;22:175. CRISPR/Cas9 ribonucleoprotein "
        "(RNP) delivery via ionizable-lipid LNPs (CrLNPs), pH-controlled RNP "
        "loading, MC3/DSPC/cholesterol/DMG-PEG optimization, N/P ratio "
        "optimization, in vitro gene editing (surrogate EGFR-L858R reporter and "
        "endogenous IL-10) in multiple cell lines, off-target analysis, in vivo "
        "delivery and gene editing in a HEK293T xenograft mouse model."
    ),
    n_records=None,  # filled in at the end of main()
)

PUBLICATION = dict(
    doi=PUB_DOI,
    pmid=None,
    title=(
        "Finely tuned ionizable lipid nanoparticles for CRISPR/Cas9 "
        "ribonucleoprotein delivery and gene editing"
    ),
    journal="Journal of Nanobiotechnology",
    year=2024,
    authors="Im SH, Jang M, Park JH, Chung HJ",
    url="https://doi.org/10.1186/s12951-024-02427-2",
)

# ---------------------------------------------------------------------
# DATA: lipids
# SMILES = standard published structures for these well-known commercial
# lipids (see provenance note at top of file) -- NOT taken from the paper.
# ---------------------------------------------------------------------
LIPIDS = [
    dict(
        common_name="DLin-MC3-DMA (MC3)",
        lipid_code="MC3",
        lipid_class="ionizable",
        smiles="O=C(OC(CCCCCCCC/C=C\C/C=C\CCCCC)CCCCCCCC/C=C\C/C=C\CCCCC)CCCN(C)C",
        note=(
            "IUPAC name given verbatim in paper Methods: (6Z,9Z,28Z,31Z)-"
            "heptatriaconta-6,9,28,31-tetraen-19-yl 4-(dimethylamino)butanoate. "
            "Main ionizable lipid used throughout; purchased from MedKoo Biosciences."
        ),
    ),
    dict(
        common_name="ALC-0315",
        lipid_code="ALC-0315",
        lipid_class="ionizable",
        smiles="OCCCCN(CCCCCCOC(=O)C(CCCCCC)CCCCCCCC)CCCCCCOC(=O)C(CCCCCC)CCCCCCCC",
        note=(
            "Named in paper Methods (purchased from MedKoo Biosciences) as an "
            "alternative ionizable lipid tested in Fig. S13 (equivalent CrLNP "
            "formulation, smaller size, <5% indels vs MC3). SMILES = standard "
            "published ALC-0315 structure, not given in the paper itself."
        ),
    ),
    dict(
        common_name="SM-102",
        lipid_code="SM-102",
        lipid_class="ionizable",
        smiles="CCCCCCCCCCCOC(=O)CCCCCN(CCO)CCCCCCCC(=O)OC(CCCCCCCC)CCCCCCCC",
        note=(
            "IUPAC name given in paper Methods: heptadecan-9-yl 8-((2-hydroxyethyl)"
            "(6-oxo-6-(undecyloxy)hexyl)amino)octanoate. Alternative ionizable "
            "lipid tested in Fig. S13 (smaller size, <5% indels vs MC3)."
        ),
    ),
    dict(
        common_name="ALC-0159",
        lipid_code="ALC-0159",
        lipid_class="peg",
        smiles=None,  # PEG-lipid, polydisperse -> filled programmatically below
        note=(
            "Named in paper Methods as purchased from MedKoo Biosciences "
            "(methoxypolyethyleneglycoloxy(2000)-N,N-ditetradecylacetamide). "
            "NOTE: the paper does not report actually using ALC-0159 in any "
            "reported CrLNP formulation (all formulations use DMG-PEG as the "
            "PEG-lipid) -- included here for completeness/for future use only, "
            "and is not linked to any formulation below."
        ),
    ),
    dict(
        common_name="DOTAP",
        lipid_code="DOTAP",
        lipid_class="cationic",
        smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)[N+](C)(C)C",
        note=(
            "1,2-dioleoyl-3-trimethylammonium-propane; purchased from Avanti "
            "Polar Lipids. Used as a comparator cationic-lipid formulation "
            "(Fig. 2-4, Fig. S3) and in a DOTAP mol% titration (Fig. S3)."
        ),
    ),
    dict(
        common_name="DSPC",
        lipid_code="DSPC",
        lipid_class="helper",
        smiles="CCCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC",
        note="1,2-distearoyl-sn-glycero-3-phosphocholine; purchased from Avanti Polar Lipids; helper lipid in all CrLNP formulations.",
    ),
    dict(
        common_name="Cholesterol",
        lipid_code="Chol",
        lipid_class="sterol",
        smiles="CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
        note="Purchased from Avanti Polar Lipids; sterol component in all CrLNP formulations.",
    ),
    dict(
        common_name="DMG-PEG2000",
        lipid_code="DMG-PEG2000",
        lipid_class="peg",
        smiles=dmg_peg2000_smiles(45),
        note=(
            "1,2-dimyristoyl-rac-glycero-3-methoxypolyethylene glycol, MW 2000; "
            "purchased from Avanti Polar Lipids. PEG-lipid used in all reported "
            "CrLNP formulations. SMILES uses an approximate/representative PEG "
            "chain length (n=45 -CH2CH2O- units, ~ average MW 2000) since PEG-"
            "lipids are polydisperse polymers, not a single defined structure."
        ),
    ),
]
# ALC-0159 SMILES (also approximate/representative for the same reason as DMG-PEG2000)
for _l in LIPIDS:
    if _l["lipid_code"] == "ALC-0159":
        _l["smiles"] = (
            "CCCCCCCCCCCCCCN(CCCCCCCCCCCCCC)C(=O)C"
            + "OCC" * 45
            + "OC"
        )

# ---------------------------------------------------------------------
# DATA: formulations
# Molar-ratio formula (paper Methods): DLin-MC3-DMA/DSPC/Cholesterol/DMG-PEG
#   = 50 / X / (38.5-X) / 1.5, where X = DSPC molar ratio.
# Optimal formulation determined in the paper: MC3 50%, DSPC 10%,
# Cholesterol 28.5%, DMG-PEG 1.5%, N/P ratio 11 (pH 6.0 RNP loading) --
# this is "CrLNP6.0" and is the formulation used for the main in vitro
# and all in vivo experiments (Fig. 2-6).
# Ethanol-mixing prep (all formulations): Ignite (Precision Nanosystems)
# microfluidic mixer, flow rate 12 mL/min; lipids in ethanol mixed 1:3
# (v/v) with Cas9 RNP in PBS at the stated pH for 10 min; dialyzed
# (Slide-A-Lyzer, MWCO 20 kDa) 2 h at 4C.
# ---------------------------------------------------------------------
FORMULATIONS = [
    # --- pH-screen formulations (same lipid ratio & N/P=11, RNP loading pH varied) ---
    dict(
        formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal",
        ionizable="MC3", helper="DSPC", sterol="Chol", peg="DMG-PEG2000",
        ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=28.5, peg_mol_pct=1.5,
        cationic_lipid_to_cargo_charge_ratio=11,
        mixing_method="ethanol mixing (Ignite, Precision Nanosystems, 12 mL/min)",
        aqueous_buffer="PBS, pH 6.0 (RNP loading)",
        dialysis_buffer="Slide-A-Lyzer dialysis cassette, MWCO 20 kDa, 2 h at 4C",
        notes=(
            "'CrLNP6.0' -- the optimal formulation (MC3 50%, DSPC 10%, N/P 11, "
            "pH 6.0 RNP loading) selected for the main in vitro and all in vivo "
            "experiments (Fig. 2-6)."
        ),
    ),
    dict(
        formulation_id="Im2024_CrLNP_MC3_pH7.4",
        ionizable="MC3", helper="DSPC", sterol="Chol", peg="DMG-PEG2000",
        ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=28.5, peg_mol_pct=1.5,
        mixing_method="ethanol mixing (Ignite, Precision Nanosystems, 12 mL/min)",
        aqueous_buffer="PBS, pH 7.4 (RNP loading)",
        dialysis_buffer="Slide-A-Lyzer dialysis cassette, MWCO 20 kDa, 2 h at 4C",
        notes="'CrLNP7.4' comparator -- same lipid composition as the optimal formulation, RNP loaded at physiological pH instead of pH 6.0.",
    ),
]
for _ph in ["4.0", "4.5", "5.0", "5.5", "6.5", "7.0"]:
    FORMULATIONS.append(dict(
        formulation_id=f"Im2024_CrLNP_MC3_pH{_ph}",
        ionizable="MC3", helper="DSPC", sterol="Chol", peg="DMG-PEG2000",
        ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=28.5, peg_mol_pct=1.5,
        mixing_method="ethanol mixing (Ignite, Precision Nanosystems, 12 mL/min)",
        aqueous_buffer=f"PBS, pH {_ph} (RNP loading)",
        dialysis_buffer="Slide-A-Lyzer dialysis cassette, MWCO 20 kDa, 2 h at 4C",
        notes=f"pH-screen formulation (RNP loading pH {_ph}); used in Fig. 2A (Cas9 storage-pH cleavage assay) and Fig. 3F (gene-editing pH titration).",
    ))

# --- alternative ionizable lipids (Fig. S13) ---
for _code, _name in [("ALC-0315", "ALC0315"), ("SM-102", "SM102")]:
    FORMULATIONS.append(dict(
        formulation_id=f"Im2024_CrLNP_{_name}_pH6.0",
        ionizable=_code, helper="DSPC", sterol="Chol", peg="DMG-PEG2000",
        ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=28.5, peg_mol_pct=1.5,
        cationic_lipid_to_cargo_charge_ratio=11,
        mixing_method="ethanol mixing (Ignite, Precision Nanosystems, 12 mL/min)",
        aqueous_buffer="PBS, pH 6.0 (RNP loading)",
        dialysis_buffer="Slide-A-Lyzer dialysis cassette, MWCO 20 kDa, 2 h at 4C",
        notes=(
            f"Equivalent CrLNP formulation with {_code} substituted for MC3 as the "
            "ionizable lipid (Fig. S13). Smaller hydrodynamic size and less "
            "effective gene editing (<5% indels) than the MC3 formulation."
        ),
    ))

# --- DOTAP comparator (composition not fully specified in this paper) ---
FORMULATIONS.append(dict(
    formulation_id="Im2024_LNP_DOTAP_comparator",
    fifth_component="DOTAP",
    mixing_method="ethanol mixing (Ignite, Precision Nanosystems, 12 mL/min)",
    notes=(
        "Cationic-lipid comparator LNP formulation containing DOTAP (per ref. "
        "[31] in the paper); size 180.6 nm, zeta +21.1 mV, sgRNA loading 95.6%. "
        "Exact lipid molar ratios are NOT given in this paper's text -- only a "
        "DOTAP mol% titration (0-60%) is shown in Fig. S3 without a printed "
        "table of values. Left ionizable/helper/sterol/peg mol% NULL here; "
        "fill in from ref. [31] if you have it, or digitize Fig. S3 if you "
        "need the titration series."
    ),
))

# --- MC3/DSPC ratio screen (Fig. 4A) -- only the 2 points with an explicit % in text ---
FORMULATIONS.append(dict(
    formulation_id="Im2024_CrLNP_MC3-50_DSPC-40",
    ionizable="MC3", helper="DSPC", sterol="Chol", peg="DMG-PEG2000",
    ionizable_mol_pct=50, helper_mol_pct=40, sterol_mol_pct=8.5, peg_mol_pct=1.5,
    mixing_method="ethanol mixing (Ignite, Precision Nanosystems, 12 mL/min)",
    aqueous_buffer="PBS, pH 6.0 (RNP loading)",
    notes=(
        "Part of the MC3:DSPC ratio screen in Fig. 4A (MC3 fixed at 50%, DSPC "
        "varied 10/20/30/40%, cholesterol = 98.5-MC3-DSPC, PEG fixed 1.5%). "
        "Only this point and the 10% DSPC point (= the optimal formulation "
        "above) have an explicit percentage stated in the running text; the "
        "rest of the 4x3 grid shown in Fig. 4A has no printed values and was "
        "not digitized here -- see the notes at the top of this script."
    ),
))

# --- N/P ratio screen (Fig. 4B) -- composition-only rows, no exact editing % given per point ---
for _np in [5, 7, 9, 13]:
    FORMULATIONS.append(dict(
        formulation_id=f"Im2024_CrLNP_MC3_pH6.0_NP{_np}",
        ionizable="MC3", helper="DSPC", sterol="Chol", peg="DMG-PEG2000",
        ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=28.5, peg_mol_pct=1.5,
        cationic_lipid_to_cargo_charge_ratio=_np,
        mixing_method="ethanol mixing (Ignite, Precision Nanosystems, 12 mL/min)",
        aqueous_buffer="PBS, pH 6.0 (RNP loading)",
        notes=(
            f"Part of the N/P ratio screen in Fig. 4B (N/P = {_np}). Text only "
            "states the qualitative trend ('gradual increase, plateaued at N/P "
            "11 and above') -- no per-point percentage was printed, so no "
            "experiments row is attached to this formulation. N/P=11 is the "
            "optimal formulation above."
        ),
    ))

# ---------------------------------------------------------------------
# DATA: physicochemical_measurements
# ---------------------------------------------------------------------
PHYS_MEASUREMENTS = [
    dict(formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", size_nm=350.2,
         zeta_potential_mv=-2.4, batch_or_replicate_label="DLS (Fig. 2B/C)"),
    dict(formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", size_nm=200.0,
         batch_or_replicate_label="cryo-TEM (Fig. 2D)"),
    dict(formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", encapsulation_efficiency_pct=56.3,
         batch_or_replicate_label="Cas9 loading efficiency (Fig. 2F)"),
    dict(formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", encapsulation_efficiency_pct=75.3,
         batch_or_replicate_label="sgRNA loading efficiency (Fig. 2F)"),
    dict(formulation_id="Im2024_CrLNP_MC3_pH7.4", size_nm=95.2,
         zeta_potential_mv=-4.3, batch_or_replicate_label="DLS (Fig. 2B/C)"),
    dict(formulation_id="Im2024_CrLNP_MC3_pH7.4", encapsulation_efficiency_pct=46.4,
         batch_or_replicate_label="Cas9 loading efficiency (Fig. 2F)"),
    dict(formulation_id="Im2024_CrLNP_MC3_pH7.4", encapsulation_efficiency_pct=37.3,
         batch_or_replicate_label="sgRNA loading efficiency (Fig. 2F)"),
    dict(formulation_id="Im2024_LNP_DOTAP_comparator", size_nm=180.6,
         zeta_potential_mv=21.1, batch_or_replicate_label="DLS (Fig. 2B/C)"),
    dict(formulation_id="Im2024_LNP_DOTAP_comparator", encapsulation_efficiency_pct=95.6,
         batch_or_replicate_label="sgRNA loading efficiency (text, Results)"),
    dict(formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", pdi=None,
         batch_or_replicate_label="apparent pKa (TNS assay) = 6.71 (Fig. 2E) -- see notes",
         ),
]

# ---------------------------------------------------------------------
# DATA: experiments
# ---------------------------------------------------------------------
EXPERIMENTS = []

# Cas9 RNP cleavage activity after storage at various pH (Fig. 2A) --
# free RNP stability assay (not yet formulated as an LNP), target: EGFR
_cleavage_by_ph = {
    "4.0": 0.0, "4.5": 89.0, "5.0": 93.0, "5.5": 95.0,
    "6.0": 95.0, "6.5": 95.0, "7.0": 93.0, "7.4": 95.0,
}
for _ph, _val in _cleavage_by_ph.items():
    EXPERIMENTS.append(dict(
        formulation_id=None,
        cargo_type="RNP", target_gene="EGFR (L858R)", model_type="in vitro (purified Cas9 RNP + target DNA)",
        value_name="Cas9 cleavage activity after storage at given pH (%)", value=_val,
        notes=f"storage pH = {_ph}; Fig. 2A. 'DNA only' and 'storage buffer' control lanes not included as rows.",
    ))

# Gene editing efficiency vs RNP-loading pH, surrogate EGFR reporter, 80 ug/mL CrLNP (Fig. 3F, text endpoints only)
EXPERIMENTS.append(dict(
    formulation_id="Im2024_CrLNP_MC3_pH4.0", cargo_type="RNP", target_gene="EGFR (L858R) surrogate reporter",
    model_type="HEK293T (surrogate reporter)", dose=80, dose_unit="ug/mL",
    value_name="gene editing efficiency (%RFP+GFP+)", value=19.2,
    notes="Fig. 3F; text-stated low end of the pH 4.0-6.0 dose-response.",
))
EXPERIMENTS.append(dict(
    formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", cargo_type="RNP", target_gene="EGFR (L858R) surrogate reporter",
    model_type="HEK293T (surrogate reporter)", dose=80, dose_unit="ug/mL",
    value_name="gene editing efficiency (%RFP+GFP+)", value=53.0,
    notes="Fig. 3F; text-stated high end of the pH 4.0-6.0 dose-response.",
))

# MC3:DSPC ratio effect on gene editing, surrogate reporter (Fig. 4A, text values)
EXPERIMENTS.append(dict(
    formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", cargo_type="RNP", target_gene="EGFR (L858R) surrogate reporter",
    model_type="HEK293T (surrogate reporter)",
    value_name="gene editing efficiency (%RFP+GFP+)", value=51.9,
    notes="Fig. 4A; MC3 50%, DSPC 10%.",
))
EXPERIMENTS.append(dict(
    formulation_id="Im2024_CrLNP_MC3-50_DSPC-40", cargo_type="RNP", target_gene="EGFR (L858R) surrogate reporter",
    model_type="HEK293T (surrogate reporter)",
    value_name="gene editing efficiency (%RFP+GFP+)", value=36.7,
    notes="Fig. 4A; MC3 50%, DSPC 40%.",
))

# Cell-line gene editing (endogenous IL-10) at MC3=50% (Fig. 4G, text values)
EXPERIMENTS.append(dict(
    formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", cargo_type="RNP", target_gene="IL-10",
    model_type="CT26 (murine colon cancer)",
    value_name="indel frequency (%)", value=19.6,
    notes="Fig. 4G; highest-editing cell line at MC3 50%.",
))
EXPERIMENTS.append(dict(
    formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", cargo_type="RNP", target_gene="IL-10",
    model_type="Raw264.7 (murine macrophage)",
    value_name="indel frequency (%)", value=3.2,
    notes="Fig. 4G; second-highest-editing cell line at MC3 50%.",
))

# T7E1 assay, CT26, IL-10, comparing formulations/Cas9:sgRNA ratios (Fig. 4D, gel-lane % labels)
for _label, _formulation, _val in [
    ("No treat", None, 0.0),
    ("CMAX", None, 11.4),
    ("CrLNP7.4 (Cas9:sgRNA 1:3)", "Im2024_CrLNP_MC3_pH7.4", 0.0),
    ("LNP/DOTAP", "Im2024_LNP_DOTAP_comparator", 4.4),
    ("CrLNP6.0 (Cas9:sgRNA 1:1)", "Im2024_CrLNP_MC3_pH6.0_optimal", 2.5),
    ("CrLNP6.0 (Cas9:sgRNA 1:3)", "Im2024_CrLNP_MC3_pH6.0_optimal", 20.1),
]:
    EXPERIMENTS.append(dict(
        formulation_id=_formulation, cargo_type="RNP", target_gene="IL-10",
        model_type="CT26 (murine colon cancer)",
        value_name="indel frequency (%) - T7E1 assay", value=_val,
        batch_or_individual_or_barcoded=_label,
        notes=f"Fig. 4D, lane '{_label}'. 'CMAX' = CRISPRMAX(TM) lipofection positive control (not an LNP formulation).",
    ))

# NGS indel frequency, CrLNP6.0, CT26, IL-10 (Fig. 4E) + allele breakdown (Fig. 4F)
EXPERIMENTS.append(dict(
    formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", cargo_type="RNP", target_gene="IL-10",
    model_type="CT26 (murine colon cancer)",
    value_name="indel frequency (%) - targeted deep sequencing (NGS)", value=45.2,
    notes="Fig. 4E.",
))
for _variant, _val, _desc in [
    ("#1 (-1 bp)", 36.1, "predominant edited allele, 1 bp deletion"),
    ("#2 (-2 bp)", 2.7, "minor edited allele, 2 bp deletion"),
    ("#3 (-2 bp)", 2.1, "minor edited allele, 2 bp deletion (different site)"),
    ("#4 (-3 bp)", 0.8, "minor edited allele, 3 bp deletion"),
]:
    EXPERIMENTS.append(dict(
        formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", cargo_type="RNP", target_gene="IL-10",
        model_type="CT26 (murine colon cancer)",
        value_name="allele frequency (%) - individual NGS variant call", value=_val,
        batch_or_individual_or_barcoded=_variant, notes=f"Fig. 4F; {_desc}.",
    ))

# Storage stability at 4C, CT26, IL-10 (Fig. 4H)
for _day, _val in [(1, 61.9), (7, 56.3), (14, 19.3)]:
    EXPERIMENTS.append(dict(
        formulation_id="Im2024_CrLNP_MC3_pH6.0_optimal", cargo_type="RNP", target_gene="IL-10",
        model_type="CT26 (murine colon cancer)",
        value_name="indel frequency (%) after storage at 4C", value=_val,
        notes=f"Fig. 4H; storage_day={_day}.",
    ))

# In vivo dosing (Methods, "Animal experiments"): CrLNPs (30 uL) injected
# intratumorally at a dose of sgRNA 0.5 mg/kg -- this dosing regimen is
# described once in Methods and applies to both the Fig. 5 (AF647-Cas9
# delivery) and Fig. 6 (gene editing) in vivo experiments, for every group
# that actually received an injection ("No treat" gets no dose).
_IN_VIVO_DOSE = 0.5
_IN_VIVO_DOSE_UNIT = "mg/kg (sgRNA)"

# In vivo Cas9 delivery, HEK293T xenograft, tumor tissue, AF647 flow cytometry (Fig. 5E-G)
for _label, _formulation, _val, _kind, _dosed in [
    ("No treat (representative)", None, 0.07, "representative sample", False),
    ("RNP only (representative)", None, 1.37, "representative sample", True),
    ("CrLNP6.0 (representative)", "Im2024_CrLNP_MC3_pH6.0_optimal", 5.80, "representative sample", True),
    ("RNP only (group mean, n=3)", None, 3.2, "group mean", True),
    ("CrLNP6.0 (group mean, n=3)", "Im2024_CrLNP_MC3_pH6.0_optimal", 6.1, "group mean", True),
]:
    EXPERIMENTS.append(dict(
        formulation_id=_formulation, cargo_type="RNP (Cas9-AF647 conjugate)", target_gene=None,
        model_type="HEK293T xenograft (BALB/c nude mice, s.c.)", delivery_target="tumor",
        route_of_administration="intratumoral",
        dose=_IN_VIVO_DOSE if _dosed else None, dose_unit=_IN_VIVO_DOSE_UNIT if _dosed else None,
        value_name="%AF647-positive cells (Cas9 delivery, flow cytometry, tumor tissue, 72h)", value=_val,
        batch_or_individual_or_barcoded=_kind, notes=f"Fig. 5E-G, '{_label}'.",
    ))

# IVIS radiance kinetics, naked RNP vs CrLNP6.0 (Fig. 5B/C, text percentages)
for _label, _formulation, _timepoint, _val, _direction in [
    ("RNP only", None, "24h", 68.0, "decrease vs 1h"),
    ("RNP only", None, "72h", 89.3, "decrease vs 1h"),
    ("CrLNP6.0", "Im2024_CrLNP_MC3_pH6.0_optimal", "24h", 76.6, "remaining vs 1h"),
    ("CrLNP6.0", "Im2024_CrLNP_MC3_pH6.0_optimal", "72h", 64.4, "remaining vs 1h"),
]:
    EXPERIMENTS.append(dict(
        formulation_id=_formulation, cargo_type="RNP (Cas9-AF647 conjugate)", target_gene=None,
        model_type="HEK293T xenograft (BALB/c nude mice, s.c.)", delivery_target="tumor",
        route_of_administration="intratumoral", dose=_IN_VIVO_DOSE, dose_unit=_IN_VIVO_DOSE_UNIT,
        value_name=f"%IVIS radiance {_direction} ({_timepoint})", value=_val,
        batch_or_individual_or_barcoded=_label, notes="Fig. 5B/C.",
    ))

# In vivo gene editing, HEK293T xenograft, surrogate reporter (Fig. 6C/D)
for _label, _formulation, _val, _kind, _dosed in [
    ("No treat (representative)", None, 0.98, "representative sample", False),
    ("RNP only (representative)", None, 0.65, "representative sample", True),
    ("CrLNP6.0 scr (representative)", None, 0.82, "representative sample", True),
    ("CrLNP6.0 (representative)", "Im2024_CrLNP_MC3_pH6.0_optimal", 4.01, "representative sample", True),
    ("CrLNP6.0 (group mean, n=3)", "Im2024_CrLNP_MC3_pH6.0_optimal", 2.7, "group mean", True),
]:
    EXPERIMENTS.append(dict(
        formulation_id=_formulation, cargo_type="RNP", target_gene="EGFR (L858R) surrogate reporter",
        model_type="HEK293T xenograft (BALB/c nude mice, s.c.)", delivery_target="tumor",
        route_of_administration="intratumoral",
        dose=_IN_VIVO_DOSE if _dosed else None, dose_unit=_IN_VIVO_DOSE_UNIT if _dosed else None,
        value_name="gene editing efficiency (%EGFP+ in tumor)", value=_val,
        batch_or_individual_or_barcoded=_kind,
        notes=(
            f"Fig. 6C-D, '{_label}'. Text only states no-treat/RNP-only/scr group "
            "means as an upper bound ('<0.74%'), not exact values -- only the "
            "individual representative-sample values (printed on the scatter "
            "plots) are included as exact numbers for those three groups."
        ),
    ))

# ---------------------------------------------------------------------
# DATA: sgRNA sequences
#   - EGFR (L858R) surrogate-reporter sgRNA: transcribed from Fig. 3E
#     (MEDIUM confidence -- small inline diagram; spot-check recommended)
#   - IL-10 sgRNA 1-12: Figure S10C (HIGH confidence -- clean table image)
# ---------------------------------------------------------------------
SGRNA_SEQUENCES = [
    dict(sgrna_id="Im2024_sgEGFR_L858R", target_sequence="CAAGATCACAGATTTTGGG",
         pam="GGG", target_gene="EGFR (L858R) surrogate reporter",
         note="Transcribed from Fig. 3E inline diagram (MEDIUM confidence -- recommend spot-check against PDF)."),
]
_IL10_SGRNAS = {
    1: "GCTAACCGACTCCTTAATGC", 2: "GGATCATTTCCGATAAGGCT", 3: "GCGCCTCAGCCGCATCCTGA",
    4: "AGACCCTCAGGATGCGGCTG", 5: "CCTGGTAGAAGTGATGCCCC", 6: "GTAATAAATATTTCGGAGAG",
    7: "GATCCAGGGATCTTAGCTAA", 8: "TATTGTCTTCCCGGCTGTAC", 9: "GCATGTGGCTCTGGCCGACT",
    10: "CCTTGTAGACACCTTGGTCT", 11: "GGTGAAGAGTGATTTTAATA", 12: "TCATGCCAGTCAGTAAGAGC",
}
for _n, _seq in _IL10_SGRNAS.items():
    SGRNA_SEQUENCES.append(dict(
        sgrna_id=f"Im2024_sgIL10_{_n}", target_sequence=_seq,
        pam="AGG" if _n == 5 else None,  # only sgRNA-5's PAM is legible in Fig. 4C context
        target_gene="IL-10",
        note="Figure S10C (HIGH confidence, clean table render).",
    ))

# ---------------------------------------------------------------------
# DATA: PCR primers (Table S1 = target-locus primers per IL-10 sgRNA;
# Table S2 = off-target-site primers). Both tables give a 1st-PCR primer
# pair (locus-specific) and a 2nd-PCR primer pair (adapter-tailed, for
# amplicon NGS library prep) -- stored as two rows per site/sgRNA.
# ---------------------------------------------------------------------
PCR_PRIMERS = []

_TABLE_S1 = {
    # sgRNA: (1st_fwd, 1st_rev, 2nd_fwd, 2nd_rev)
    1: ("ATCCACAGATGAGGGCCTCT", "TTCCCCCAGACCATCTCCAT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTCCAGTCCTTGCATTCACGTTC",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAGTCCCGTCCCTAATCGCTTG"),
    2: ("ATCCACAGATGAGGGCCTCT", "TTCCCCCAGACCATCTCCAT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCAGCAACAGATCACCATTCC",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTATGCTCCTTGATTTCTGGGCC"),
    3: ("ATCCACAGATGAGGGCCTCT", "TTCCCCCAGACCATCTCCAT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTCAGAGAAGCATGGCCCAGAA",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTATGACTGGGCTGTAGGAGACA"),
    4: ("ATCCACAGATGAGGGCCTCT", "TTCCCCCAGACCATCTCCAT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTCAGAGAAGCATGGCCCAGAA",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTATGACTGGGCTGTAGGAGACA"),
    5: ("ATCCACAGATGAGGGCCTCT", "TTCCCCCAGACCATCTCCAT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTCACACCCAACCTCTGATCCC",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTACTTCAGCTTCTCACCCAGGG"),
    6: ("TCATGCTGCTCCTCCCCTAT", "ACAAAGGCAGACAAACAATACACC",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTTCCAGGACCTAGACAGAGCT",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTATTGGGCTTCTTTCTAAATAGTTCAC"),
    7: ("TCATGCTGCTCCTCCCCTAT", "ACAAAGGCAGACAAACAATACACC",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTATGAAAAGCTAAAACCTGCA",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAAAATAGAATGGGAACTGAGGTATCA"),
    8: ("ATCCACAGATGAGGGCCTCT", "TTCCCCCAGACCATCTCCAT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCTCTTGCACTACCAAAGCC",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAAGAAAGTCTTCACCTGGCTGA"),
    9: ("ATCCACAGATGAGGGCCTCT", "TTCCCCCAGACCATCTCCAT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTTGCTGCCTGCTCTTACTGAC",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTACAGGAAGAAAGGCTAGGCGA"),
    10: ("TCATGCTGCTCCTCCCCTAT", "ACAAAGGCAGACAAACAATACACC",
         "ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCTCAGCATCCTTCCCAGG",
         "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAAGCTCTGTCTAGGTCCTGGA"),
    11: ("ATCCACAGATGAGGGCCTCT", "TTCCCCCAGACCATCTCCAT",
         "ACACTCTTTCCCTACACGACGCTCTTCCGATCTCCCCAAGTACCATGGATGCA",
         "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTATGCGCTTTGGTGAGTAGACA"),
    12: ("ATCCACAGATGAGGGCCTCT", "TTCCCCCAGACCATCTCCAT",
         "ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCTCTTGCACTACCAAAGCC",
         "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAAGAAAGTCTTCACCTGGCTGA"),
}
for _n, (f1, r1, f2, r2) in _TABLE_S1.items():
    PCR_PRIMERS.append(dict(primer_name=f"IL-10 sgRNA-{_n} target locus - 1st PCR",
                             forward_primer=f1, reverse_primer=r1, purpose="target_locus"))
    PCR_PRIMERS.append(dict(primer_name=f"IL-10 sgRNA-{_n} target locus - 2nd PCR (adapter-tailed)",
                             forward_primer=f2, reverse_primer=r2, purpose="target_locus"))

_TABLE_S2 = {
    # off_target_n: (target_seq_with_mismatch, chrom, 1st_fwd, 1st_rev, 2nd_fwd, 2nd_rev)
    1: ("CCTGGTAtAAGTGAgGCCCtGGG", "chr8",
        "GGTGCTAGCAATGGAACCCT", "TGCCTTGTCCGTTGTAGACC",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTAATCCTGTCGCAAAGAGTGGG",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAAGACCACACAAGTACGGCAT"),
    2: ("CCTGGaAaAtGTGATGCCCCTGG", "chr5",
        "AGGCAAATGGATGGACCTGG", "TGAGTGCTGTGTACCAGTGC",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTAGCTACTTGTACAACCATATTCTCTCT",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAGGGCACACATCAAACCTCA"),
    3: ("ttTGGTAGAAAaTGATGCCCAGG", "chr5",
        "GGAATGGCCTCTGCAGACTT", "GGTGGAAGACGAGGGAAGTG",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTTGATCCTTCACTGCACAGCG",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTGCCTCAACCTCCCAAGTG"),
    4: ("tgTGGTAGAAGaGATGCCCTGG", "chr1",
        "GGGCAAGCCTTTCCCCTTAT", "CTGCCCTACCCCTCAGTAGT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTTGCTCCAGTTGTTCGGGATC",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAAGGATATGGCAGCCAAGCAA"),
    5: ("CCTGGTAGAAGTGAaGatCCAGG", "chr12",
        "TCAAGGGTTGGGGCAAAGTT", "CCACCCATGATTCCTGCT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTATGTGGTTGGTTGCTGGGAT",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCAGCCCAAGTCTCTGAGGAC"),
    6: ("CCTtGTGAAGTGATGCtCCTGG", "chr12",
        "AAACCTTTGTGAGTGGGCCA", "TGGATGCTTGAGGAAGGCTG",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTAGGCTATGGTCTCAGCACTC",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCATCCTCGGTTGGTGAACT"),
    7: ("CCTGGTAGAAGTtATGttCCAGG", "chr4",
        "GACTGGGGGAAGGACAGTTG", "CCACCACCACAGGCATACAT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTCTGGTCCTCGTTGTCTTCCC",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTTAGTGTGTGCCCTTTGCTCC"),
    8: ("CCTGGaAgGaAGTGATGCCtCAGG", "chr16",
        "TAGAGACCCCTCAGCTGTCCC", "CACATCGCTATCAGCCTCGT",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTCACCTAGCAGCCCTTCCAAG",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTAAGATGTGTCTGCCTCTGCC"),
    9: ("CCTGGTAtAtGTGATGCCCaAGG", "chrX",
        "ATCAGCAGACCTGGGAGACT", "GCTGACTGGTAAGCTCTGGG",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCTAACGCTGAGCCATCTCTTCA",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTGCCATGCATTCGTATAGCTTT"),
    10: ("gCTGGcAGAgGTGATGCCCCAGG", "chr11",
         "CCTTCGTTTCCCATCCTGCT", "TGGGCCTCATAAGCTGGTTG",
         "ACACTCTTTCCCTACACGACGCTCTTCCGATCTCATGGAGAACCTGAGGACAGC",
         "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTTTCTCCTCTCCATCCTCAGCA"),
    11: ("CCcGGTAGAAGTaAgGCCCCAGG", "chr11",
         "TGAACTCTCTGCCTTGCCTG", "GCCAGCCTGGTCTACAATGT",
         "ACACTCTTTCCCTACACGACGCTCTTCCGATCTAAAAGAACACACTGTGAGCCT",
         "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTGGGACTCCTGGTTCTTCTT"),
    12: ("CCaGGTAGAAGgGATGCaCCTGG", "chr13",
         "GAAGTTGCCAGGCTGCATTC", "ATCTGTAGGTGGCTAAGCGC",
         "ACACTCTTTCCCTACACGACGCTCTTCCGATCTAGCCATCAACACTGCAGGTT",
         "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCTTCCTTTTAATTTCATTACACCAGT"),
    13: ("CCTGGTAGAAGTGcTtCCtCAGG", "chr3",
         "TGGGGATATGTACTGGGGCA", "GCCCAGAAGAAAGATGCCCT",
         "ACACTCTTTCCCTACACGACGCTCTTCCGATCTTCTGCTACAAGCTTCCTGCC",
         "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCAGAGGCTCAGATGGTTCCG"),
}
for _n, (_seq, _chrom, f1, r1, f2, r2) in _TABLE_S2.items():
    PCR_PRIMERS.append(dict(primer_name=f"IL-10 sgRNA-off-target-{_n} ({_chrom}) - 1st PCR",
                             forward_primer=f1, reverse_primer=r1, purpose="off_target"))
    PCR_PRIMERS.append(dict(primer_name=f"IL-10 sgRNA-off-target-{_n} ({_chrom}) - 2nd PCR (adapter-tailed)",
                             forward_primer=f2, reverse_primer=r2, purpose="off_target"))


# ---------------------------------------------------------------------
# main()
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

    # --- idempotency: wipe any rows previously loaded from this dataset ---
    print("Clearing any previous rows from this dataset (safe re-run) ...")
    cur.execute("DELETE FROM pcr_primers WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM sgrna_sequences WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM experiments WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM physicochemical_measurements WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM formulations WHERE source_dataset = ?", (DATASET_ID,))
    # NOTE: lipids are deliberately NOT deleted here. Your unified database
    # shares common lipids (DSPC, cholesterol, ...) across many datasets --
    # this script may match and reuse a lipid row that another dataset's
    # loader created (or vice versa). Deleting rows tagged with this
    # dataset's id could try to delete a lipid another dataset's
    # formulations still reference (-> FOREIGN KEY constraint failed), and
    # is unnecessary anyway: the lipid-loading step below is itself
    # idempotent (match-by-SMILES upsert), so re-running this script never
    # creates duplicate or stale lipid rows.
    #
    # For the same reason, source_datasets is NOT deleted+reinserted either:
    # once this dataset owns any lipid row, that lipid's source_dataset FK
    # points at this source_datasets row, so deleting it would also fail
    # with a FOREIGN KEY error on the second run. It's upserted in place
    # below instead.

    # --- publications (keep existing row if this DOI is already present from another dataset) ---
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

    # --- source_datasets (upsert -- n_records filled in after we know the counts) ---
    n_records = len(LIPIDS) + len(FORMULATIONS) + len(PHYS_MEASUREMENTS) + \
        len(EXPERIMENTS) + len(SGRNA_SEQUENCES) + len(PCR_PRIMERS)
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

    # --- lipids ---
    # (Written without ON CONFLICT/RETURNING for compatibility with older
    # SQLite builds -- some HPC/cluster Python installs ship SQLite older
    # than 3.35, which doesn't support the RETURNING clause.)
    #
    # Ownership-aware upsert, so this never fights with other datasets that
    # share the same common lipids (DSPC, cholesterol, ...):
    #   1. If *this dataset* already owns a row with this lipid_code (i.e.
    #      a previous run of this exact script inserted it), update that
    #      row in place -- safe, it's ours, and keeps the same lipid_id
    #      across re-runs so formulations don't need to be re-pointed.
    #   2. Otherwise, if ANY row already exists with this exact SMILES
    #      (created by another dataset's loader, e.g. LNP_ML's DSPC row),
    #      just reuse its lipid_id -- do NOT modify it. Overwriting a
    #      shared lipid's source_dataset/common_name would incorrectly
    #      "steal" it from whichever dataset first added it, and would
    #      also make a later re-run of this script try to delete a row
    #      another dataset still depends on.
    #   3. Otherwise, insert a brand-new row owned by this dataset.
    #
    # The SMILES below are hand-written structures, so they are NOT in RDKit
    # canonical form. `canonical_smiles` must hold the canonical form or step 2
    # silently fails and a duplicate lipid entity is created: this is exactly
    # how a second DLin-MC3-DMA row was once inserted alongside the existing
    # lnp_ml one (same molecule, written as "O=C(OC(...))..." instead of
    # "CCCCC/C=C\\..."), which broke InChIKey matching for the most common
    # ionizable lipid in the database. Canonicalise before comparing, and
    # match on InChIKey as well, since some rows were loaded by scripts that
    # stored a non-canonical string in `canonical_smiles`.
    if not HAVE_RDKIT:
        sys.exit(
            "RDKit is required: this loader must canonicalise its SMILES before\n"
            "looking them up, or it will insert duplicate lipid entities for\n"
            "molecules the database already holds. Install RDKit and re-run."
        )

    lipid_ids = {}
    for l in LIPIDS:
        canon, ikey, mw, logp, tpsa = canonicalize(l["smiles"])

        owned = cur.execute(
            "SELECT lipid_id FROM lipids WHERE source_dataset = ? AND lipid_code = ?",
            (DATASET_ID, l["lipid_code"]),
        ).fetchone()
        if owned:
            lipid_id = owned[0]
            cur.execute(
                "UPDATE lipids SET smiles = ?, canonical_smiles = ?, inchi_key = ?, "
                "lipid_class = ?, common_name = ?, molecular_weight = ?, logp = ?, "
                "tpsa = ?, standardization_status = 'ok' WHERE lipid_id = ?",
                (l["smiles"], canon, ikey, l["lipid_class"], l["common_name"],
                 mw, logp, tpsa, lipid_id),
            )
        else:
            # Structural lookup: canonical SMILES first, then InChIKey, so a row
            # whose canonical_smiles column was filled with a raw string still
            # matches on chemistry.
            shared = cur.execute(
                "SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,)
            ).fetchone()
            if not shared:
                shared = cur.execute(
                    "SELECT lipid_id FROM lipids WHERE inchi_key = ? AND inchi_key <> ''",
                    (ikey,),
                ).fetchone()
            if shared:
                lipid_id = shared[0]  # reuse as-is, untouched
                print(f"  reusing existing lipid_id {lipid_id} for "
                      f"{l['lipid_code']} ({ikey})")
            else:
                cur.execute(
                    "INSERT INTO lipids (smiles, canonical_smiles, inchi_key, lipid_class, "
                    "common_name, lipid_code, molecular_weight, logp, tpsa, "
                    "source_dataset, standardization_status) "
                    "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'ok')",
                    (l["smiles"], canon, ikey, l["lipid_class"], l["common_name"],
                     l["lipid_code"], mw, logp, tpsa, DATASET_ID),
                )
                lipid_id = cur.lastrowid
                print(f"  inserted new lipid_id {lipid_id} for "
                      f"{l['lipid_code']} ({ikey})")
        lipid_ids[l["lipid_code"]] = lipid_id
    print(f"lipids loaded: {len(lipid_ids)} -> {lipid_ids}")

    # --- formulations ---
    for f in FORMULATIONS:
        cur.execute(
            """INSERT INTO formulations
               (formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id, fifth_component_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                cationic_lipid_to_cargo_charge_ratio, mixing_method, aqueous_buffer, dialysis_buffer, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (
                f["formulation_id"], DATASET_ID, publication_id,
                lipid_ids.get(f.get("ionizable")), lipid_ids.get(f.get("helper")),
                lipid_ids.get(f.get("peg")), lipid_ids.get(f.get("sterol")),
                lipid_ids.get(f.get("fifth_component")),
                f.get("ionizable_mol_pct"), f.get("helper_mol_pct"),
                f.get("sterol_mol_pct"), f.get("peg_mol_pct"),
                f.get("cationic_lipid_to_cargo_charge_ratio"),
                f.get("mixing_method"), f.get("aqueous_buffer"),
                f.get("dialysis_buffer"), f.get("notes"),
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

    # --- pcr_primers ---
    for p in PCR_PRIMERS:
        cur.execute(
            "INSERT INTO pcr_primers (primer_name, forward_primer, reverse_primer, purpose, "
            "publication_id, source_dataset) VALUES (?, ?, ?, ?, ?, ?)",
            (p["primer_name"], p["forward_primer"], p["reverse_primer"], p["purpose"],
             publication_id, DATASET_ID),
        )
    print(f"pcr_primers loaded: {len(PCR_PRIMERS)}")

    con.commit()

    # --- summary ---
    print("\nDone. Row counts tagged source_dataset = '%s':" % DATASET_ID)
    for tbl, col in [
        ("lipids", "source_dataset"), ("formulations", "source_dataset"),
        ("physicochemical_measurements", "source_dataset"), ("experiments", "source_dataset"),
        ("sgrna_sequences", "source_dataset"), ("pcr_primers", "source_dataset"),
    ]:
        n = cur.execute(f"SELECT COUNT(*) FROM {tbl} WHERE {col} = ?", (DATASET_ID,)).fetchone()[0]
        print(f"  {tbl:32s} {n}")
    con.close()


if __name__ == "__main__":
    sys.exit(main())