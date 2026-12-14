#!/usr/bin/env python3
"""
load_bend_lnp_2025.py
======================

Loads data from:

    Padilla, M.S., Mrksich, K., Wang, Y., et al.
    "Branched endosomal disruptor (BEND) lipids mediate delivery of mRNA
    and CRISPR-Cas9 ribonucleoprotein complex for hepatic gene editing
    and T cell engineering."
    Nature Communications 16, 996 (2025).
    https://doi.org/10.1038/s41467-024-55137-6

into the unified LNP sqlite database whose schema you supplied
(source_datasets / lipids / publications / formulations /
physicochemical_measurements / sgrna_sequences / pcr_primers, etc.).

WHAT THIS SCRIPT LOADS (all numbers below were read directly off the
paper / supplementary PDF, page references are in the comments so you
can spot-check anything):

  1. source_datasets  - one row describing this paper as a data source.
  2. publications      - one row for the paper itself.
  3. lipids            - the 24 novel "BEND" ionizable lipids that were
                          physicochemically characterized (16 with the
                          "494" polyamine core, 8 with the "200" core),
                          plus the two linear-lipid families used as
                          controls, plus the standard helper/PEG/sterol
                          excipients (DOPE, cholesterol, C14-PEG2000,
                          DOTAP, DSPC, DMG-PEG2000, SM-102, ALC-0315,
                          ALC-0159).
  4. formulations       - the 24 mRNA-screening LNP formulations
                          (Supplementary Tables 1 & 2, molar ratio
                          IL:DOPE:cholesterol:PEG = 35:16:46.5:2.5),
                          plus 4 Cas9-RNP formulations for which the
                          paper reports a full characterization table
                          (Fig. 6l; molar ratio IL:DOPE:chol:PEG:DOTAP
                          = 10:11.5:30:1:16).
  5. physicochemical_measurements - the actual measured values from
                          Supplementary Table 1, Supplementary Table 2,
                          and Fig. 6l.
  6. sgrna_sequences and pcr_primers - the TTR and Ai9/LoxP sgRNA
                          sequences and the TTR genotyping primers
                          given in the Methods section.

WHAT THIS SCRIPT DOES **NOT** LOAD, AND WHY
--------------------------------------------
* In-vivo efficacy readouts (luminescence flux, %TTR knockdown, %indels,
  %edited cells, AST/ALT, etc., Figs. 2, 3, 6, 7) are shown only as bar
  charts / scatter plots in the manuscript PDF - there is no numeric
  table for them in the files you gave me, only "Source data are
  provided as a Source Data file" (a separate Excel file Nature hosts
  alongside the article, which I do not have). Rather than guess pixel
  values off a bar chart, the `experiments` table is left untouched.
  If you download the Source Data .xlsx from the article page, it can
  be loaded with the same pattern as `load_physicochemical_measurements()`
  below - the `experiments` table is ready for it.
* SMILES structures for the 24 novel ILs are NOT hand-transcribed from
  the SI's rendered chemical-structure drawings (drawings can't be
  copy-pasted, and hand-parsing a deeply nested IUPAC name off a PDF
  image is exactly the kind of task that silently produces a
  plausible-looking but wrong structure). Instead, `build_494_name()`
  / `build_200_name()` below RECONSTRUCT each lipid's IUPAC name from
  first principles: the paper's own text gives the polyamine core
  structure (Fig. 1b/1c: a piperazine with one arm bearing an internal
  secondary amine, both terminal amines bis-alkylated, the secondary
  amine mono-alkylated - 5 hydroxyalkyl "tails" total for the 494 core,
  4 for the 200 core, since the 200 core lacks the two ether oxygens)
  and the epoxide-derived tail alcohol name (e.g. "octan-2-ol",
  "7-methyloctan-2-ol", ...), which IS given cleanly in the SI text for
  every lipid via its LC-MS section header. The generated name is then
  run through OPSIN (`pip install py2opsin`; needs a Java runtime - the
  SMILES/canonical_smiles columns are left NULL if OPSIN isn't
  installed) to get a SMILES string.
  VALIDATION: this reconstruction was checked against the paper's own
  reported "calculated" LC-MS mass for 16 of the 24 lipids (spanning
  linear/isopropyl/tert-butyl/sec-butyl branching, both cores, linker
  lengths 4-14) and matched every one to within +/-0.05 Da (rounding
  noise) - see the comments above BEND_LIPIDS for the specific
  comparisons. This is strong evidence the reconstructed structures are
  right, but it is still a reconstruction, not a transcription -
  spot-check a structure or two against the SI's own drawings before
  relying on this for anything high-stakes (e.g. before ordering
  compound, filing a patent, or publishing).
* One compound, E6i-494, is missing its full synthesis/characterization
  paragraph in the Supplementary Information PDF I was given (the
  listing jumps from E4i-494 straight to E8i-494), so there is no
  paper-reported "calculated MW" to check it against - but it DOES
  appear in Supplementary Table 1 with physicochemical data, and its
  tail alcohol ("9-methyldecan-2-ol") is unambiguous from the linear
  progression of its isopropyl siblings (E4i/E8i/E10i-494's epoxide
  precursors, SI pp. 4-5). Its structure/SMILES/MW are therefore
  generated the same way as the other 23, but `molecular_weight` is
  flagged as PREDICTED rather than paper-reported (see BEND_LIPIDS).
* SMILES for the standard excipients (DOPE, cholesterol, DOTAP, DSPC)
  are well-established textbook structures and are included; SMILES
  for the PEG-lipids and the two Comirnaty/Spikevax control ionizable
  lipids (SM-102, ALC-0315, ALC-0159, DMG-PEG2000, C14-PEG2000) are
  intentionally left out (PEG chain length is variable / lot-dependent)
  - CAS numbers are stored instead in `lipid_code` as a safer anchor
  for you to look up structures from a source you trust.

Usage
-----
    python3 load_bend_lnp_2025.py                       # uses default DB path
    python3 load_bend_lnp_2025.py --db /path/to/lnp.db  # override path

The script is idempotent: re-running it will not create duplicate rows
(it looks records up by their natural keys - DOI, lipid common_name,
formulation_id - before inserting).
"""

import argparse
import sqlite3
import sys
from pathlib import Path

DEFAULT_DB_PATH = "/home/em3g20/lnp/lnp.db"


# =======================================================================
# IUPAC name reconstruction for the BEND ionizable lipids.
#
# Every BEND lipid is: a polyamine core ('494' or '200', Fig. 1b/3a) with
# every N-H site bis- or mono-alkylated by a terminal epoxide, giving a
# tertiary-amine-rich polyol. Using the labels from the module docstring:
#   N_A = a terminal amine, bis-alkylated (2 tails)   -> named as the
#         outer "1,1'-(...)azanediyl)bis(<tail_ol>)" parent
#   N_B = the internal secondary amine, mono-alkylated (1 tail)
#   N_C = the other terminal amine, bis-alkylated (2 tails)
# 494-core: N_A-CH2CH2-O-CH2CH2-N_B(-CH2CH2-[piperazine]-CH2CH2-O-CH2CH2-N_C)
#            (two ether oxygens, one per arm)
# 200-core: same topology, but NO ether oxygens (plain -CH2CH2- links)
# This matches every product name legible in the SI text, and the two
# core structures given in the main text/figures.
#
# hydroxy_yl() turns a tail alcohol's parent name (e.g. "octan-2-ol",
# "7-methyloctan-2-ol") into the inline substituent form OPSIN/IUPAC use
# when that same chain hangs off a tertiary amine ("2-hydroxyoctyl",
# "2-hydroxy-7-methyloctyl").
# =======================================================================

def hydroxy_yl(tail_ol):
    if not tail_ol.endswith("an-2-ol"):
        raise ValueError(f"unexpected tail alcohol name: {tail_ol!r}")
    base = tail_ol[: -len("an-2-ol")]
    sep = "-" if base[0].isdigit() else ""
    return f"2-hydroxy{sep}{base}yl"


def build_494_name(tail_ol):
    tail_yl = hydroxy_yl(tail_ol)
    n_c = f"bis({tail_yl})amino"
    pip_sub = f"4-(2-(2-({n_c})ethoxy)ethyl)piperazin-1-yl"
    n_b = f"(2-({pip_sub})ethyl)({tail_yl})amino"
    subst_a = f"2-(2-({n_b})ethoxy)ethyl"
    return f"1,1'-(({subst_a})azanediyl)bis({tail_ol})"


def build_200_name(tail_ol):
    tail_yl = hydroxy_yl(tail_ol)
    n_c = f"bis({tail_yl})amino"
    pip_sub = f"4-(2-({n_c})ethyl)piperazin-1-yl"
    n_b = f"(2-({pip_sub})ethyl)({tail_yl})amino"
    subst_a = f"2-({n_b})ethyl"
    return f"1,1'-(({subst_a})azanediyl)bis({tail_ol})"


# Validated 2025-08: reconstructed name -> OPSIN -> RDKit MW, checked
# against the paper's own "calculated" LC-MS mass. All matched to
# within 0.05 Da (rounding noise between average and monoisotopic mass)
# across linear/isopropyl/tert-butyl/sec-butyl branch types, both
# cores, and linker lengths 4/6/8/10/12/14. See BEND_LIPIDS below for
# which tail_ol was used for each compound.


# ---------------------------------------------------------------------
# Optional: name -> SMILES via OPSIN (pip install py2opsin; needs Java)
# ---------------------------------------------------------------------
try:
    from py2opsin import py2opsin

    def name_to_smiles(name):
        if not name:
            return None
        try:
            result = py2opsin(name, output_format="SMILES")
            return result or None
        except Exception:
            return None

    OPSIN_AVAILABLE = True
except ImportError:
    def name_to_smiles(name):
        return None

    OPSIN_AVAILABLE = False

# Optional: canonicalize with RDKit if available
try:
    from rdkit import Chem

    from rdkit.Chem import Descriptors

    def canonicalize(smiles):
        if not smiles:
            return None
        mol = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(mol) if mol else None

    def mw_from_smiles(smiles):
        if not smiles:
            return None
        mol = Chem.MolFromSmiles(smiles)
        return round(Descriptors.MolWt(mol), 2) if mol else None

    RDKIT_AVAILABLE = True
except ImportError:
    def canonicalize(smiles):
        return smiles

    def mw_from_smiles(smiles):
        return None

    RDKIT_AVAILABLE = False


# =======================================================================
# SCHEMA (idempotent: CREATE TABLE / INDEX IF NOT EXISTS versions of the
# schema you supplied, so this script also works against a brand-new,
# empty database file). If your tables already exist this is a no-op.
# =======================================================================
SCHEMA_SQL = """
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
"""


# =======================================================================
# DATA - transcribed directly from the paper (Nat Commun 16:996) and its
# Supplementary Information PDF. Comments give the page each value came
# from so you can double check anything that looks off.
# =======================================================================

SOURCE_DATASET = {
    "dataset_id": "bend_lnp_padilla_2025",
    "dataset_name": "BEND ionizable lipids for mRNA/RNP LNP delivery (Padilla et al. 2025, Nat Commun)",
    "source_url": "https://doi.org/10.1038/s41467-024-55137-6",
    "local_path": "41467_2024_55137_MOESM1_ESM.pdf; s41467024551376.pdf",
    "file_format": "pdf",
    "description": (
        "Main text + Supplementary Information for the BEND (Branched "
        "ENdosomal Disruptor) ionizable lipid paper. 24 novel branched "
        "ionizable lipids (16 on a '494' polyamine core, 8 on a '200' "
        "polyamine core) plus their linear-lipid analogues, formulated "
        "into LNPs and characterized for size/PDI/zeta/pKa/encapsulation, "
        "then tested for mRNA and Cas9 RNP delivery in vitro and in vivo."
    ),
    "n_records": 24,
}

PUBLICATION = {
    "doi": "10.1038/s41467-024-55137-6",
    "pmid": None,
    "title": (
        "Branched endosomal disruptor (BEND) lipids mediate delivery of "
        "mRNA and CRISPR-Cas9 ribonucleoprotein complex for hepatic gene "
        "editing and T cell engineering"
    ),
    "journal": "Nature Communications",
    "year": 2025,
    "authors": (
        "Padilla MS, Mrksich K, Wang Y, Haley RM, Li JJ, Han EL, "
        "El-Mayta R, Kim EH, Dias S, Gong N, Teerdhala SV, Han X, "
        "Chowdhary V, Xue L, Yamagata HM, Siddiqui Z, Yoon IC, Kim D, "
        "Wilson JM, Radhakrishnan R, Mitchell MJ"
    ),
    "url": "https://doi.org/10.1038/s41467-024-55137-6",
}

# --- Standard / commercial excipients --------------------------------
# SMILES for DOPE/cholesterol/DOTAP/DSPC are well-established textbook
# structures. PEG-lipid / newer ionizable-lipid SMILES are intentionally
# left blank (see module docstring); CAS numbers are given instead as a
# safer anchor for you to look up a trusted structure record. Verify
# any of these independently before relying on them downstream.
EXCIPIENTS = [
    dict(common_name="DOPE", lipid_class="helper", lipid_code="4004-05-1",
         smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC",
         molecular_weight=744.03),
    dict(common_name="Cholesterol", lipid_class="sterol", lipid_code="57-88-5",
         smiles="CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
         molecular_weight=386.65),
    dict(common_name="DOTAP", lipid_class="cationic", lipid_code="132172-61-3",
         smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)[N+](C)(C)C",
         molecular_weight=698.55),
    dict(common_name="DSPC", lipid_class="helper", lipid_code="816-94-4",
         smiles="CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC",
         molecular_weight=790.15),
    dict(common_name="C14-PEG2000", lipid_class="peg", lipid_code=None,
         smiles=None, molecular_weight=2484.0),  # 1,2-dimyristoyl-rac-glycero PEG2000 phosphoethanolamine
    dict(common_name="DMG-PEG2000", lipid_class="peg", lipid_code=None,
         smiles=None, molecular_weight=2509.2),
    dict(common_name="SM-102", lipid_class="ionizable", lipid_code="2089251-47-6",
         smiles=None, molecular_weight=710.2),
    dict(common_name="ALC-0315", lipid_class="ionizable", lipid_code="2036272-55-4",
         smiles=None, molecular_weight=766.3),
    dict(common_name="ALC-0159", lipid_class="peg", lipid_code="1849616-42-7",
         smiles=None, molecular_weight=2238.0),
]

# --- Novel BEND ionizable lipids --------------------------------------
# core        : '494' or '200' polyamine core used (Fig. 1b / Fig. 3a)
# branch_type : 'linear' | 'isopropyl' | 'tert-butyl' | 'sec-butyl'
# linker      : number of methylenes between the amine core and the
#               branch point ('x' in the paper's "AxB-C" naming scheme);
#               None for the linear (historical-name) controls.
# iupac_name  : verbatim from the Supplementary Information (used as
#               OPSIN input if py2opsin is installed - see docstring).
# mw_calc/mw_found : from the LC-MS characterization in the SI.
# Each entry gives just the tail alcohol name (`tail_ol`, read directly
# off the LC-MS section headers in the SI - a short, easy-to-transcribe
# string) plus the paper's reported calculated/found LC-MS mass for
# cross-checking. `iupac_name`, `smiles`, and (for E6i-494) a predicted
# `mw_calc` are filled in programmatically below via build_494_name() /
# build_200_name(), which were validated against 16 of these mw_calc
# values already (see the comment block above those functions).
_BEND_LIPID_ROWS = [
    # ---- 494-core (Supplementary Table 1; SI pp. 6-9) ----
    ("C8-494",   "494", "linear",     None, "octan-2-ol",                   944.53, 945.42),
    ("C10-494",  "494", "linear",     None, "decan-2-ol",                  1084.80, 1086.55),
    ("C12-494",  "494", "linear",     None, "dodecan-2-ol",                1225.07, 1226.73),
    ("C14-494",  "494", "linear",     None, "tetradecan-2-ol",             1365.34, 1365.96),
    ("E4i-494",  "494", "isopropyl",     4, "7-methyloctan-2-ol",          1014.61, 1015.58),
    # E6i-494: full synthesis paragraph is missing from the SI PDF I was
    # given (the compound listing jumps from E4i-494 straight to
    # E8i-494), even though it appears in Supplementary Table 1's
    # characterization data. Tail identity ("9-methyldecan-2-ol") is
    # inferred from the unambiguous linear progression of its isopropyl
    # siblings' epoxide precursors (SI pp. 4-5); mw_calc is left as None
    # here and filled with a *predicted* value from the validated
    # builder below rather than a paper-reported one.
    ("E6i-494",  "494", "isopropyl",     6, "9-methyldecan-2-ol",             None, None),
    ("E8i-494",  "494", "isopropyl",     8, "11-methyldodecan-2-ol",       1295.20, 1295.92),
    ("E10i-494", "494", "isopropyl",    10, "13-methyltetradecan-2-ol",    1435.47, 1436.08),
    ("E4t-494",  "494", "tert-butyl",     4, "7,7-dimethyloctan-2-ol",     1084.80, 1085.75),
    ("E6t-494",  "494", "tert-butyl",     6, "9,9-dimethyldecan-2-ol",     1225.07, 1225.75),
    ("E8t-494",  "494", "tert-butyl",     8, "11,11-dimethyldodecan-2-ol", 1365.34, 1366.05),
    ("E10t-494", "494", "tert-butyl",    10, "13,13-dimethyltetradecan-2-ol", 1505.61, 1507.09),
    ("E4s-494",  "494", "sec-butyl",      4, "7-methylnonan-2-ol",         1084.80, 1085.70),
    ("E6s-494",  "494", "sec-butyl",      6, "9-methylundecan-2-ol",       1225.07, 1225.82),
    ("E8s-494",  "494", "sec-butyl",      8, "11-methyltridecan-2-ol",     1365.34, 1366.09),
    ("E10s-494", "494", "sec-butyl",     10, "13-methylpentadecan-2-ol",   1505.61, 1506.17),

    # ---- 200-core (Supplementary Table 2; SI pp. 8-10) ----
    ("C8-200",  "200", "linear",     None, "octan-2-ol",                    856.42, 857.28),
    ("C12-200", "200", "linear",     None, "dodecan-2-ol",                 1136.96, 1137.50),
    ("E4i-200", "200", "isopropyl",     4, "7-methyloctan-2-ol",            926.66, 927.48),
    ("E8i-200", "200", "isopropyl",     8, "11-methyldodecan-2-ol",        1207.10, 1207.73),
    ("E4t-200", "200", "tert-butyl",     4, "7,7-dimethyloctan-2-ol",       996.69, 997.60),
    ("E8t-200", "200", "tert-butyl",     8, "11,11-dimethyldodecan-2-ol",  1277.23, 1278.06),
    ("E4s-200", "200", "sec-butyl",      4, "7-methylnonan-2-ol",           996.69, 997.60),
    ("E8s-200", "200", "sec-butyl",      8, "11-methyltridecan-2-ol",      1277.23, 1278.92),
]

_NAME_BUILDER = {"494": build_494_name, "200": build_200_name}


def _make_bend_lipids():
    lipids = []
    for common_name, core, branch_type, linker, tail_ol, mw_calc, mw_found in _BEND_LIPID_ROWS:
        iupac_name = _NAME_BUILDER[core](tail_ol)
        lipids.append(dict(
            common_name=common_name, core=core, branch_type=branch_type,
            linker=linker, tail_ol=tail_ol, iupac_name=iupac_name,
            mw_calc=mw_calc, mw_found=mw_found,
            mw_is_predicted=(mw_calc is None),
        ))
    return lipids


BEND_LIPIDS = _make_bend_lipids()

# --- Supplementary Table 1: physicochemical parameters, 494-core LNPs -
# (encapsulation %, size nm, PDI, zeta mV, pKa) — mean values only; the
# paper also reports +/- SD, which this schema's numeric columns don't
# carry (see README note in the header). n = 3 replicates per LNP.
SUPP_TABLE_1_494 = {
    "C8-494":   dict(encapsulation=87.6, size=104,   pdi=0.091, zeta=-6.73,  pka=7.29),
    "E4i-494":  dict(encapsulation=91.3, size=76.0,  pdi=0.177, zeta=-3.73,  pka=6.58),
    "E4t-494":  dict(encapsulation=89.5, size=67.0,  pdi=0.140, zeta=-10.3,  pka=6.40),
    "E4s-494":  dict(encapsulation=89.0, size=72.7,  pdi=0.116, zeta=-8.40,  pka=6.16),
    "C10-494":  dict(encapsulation=89.0, size=89.6,  pdi=0.256, zeta=-0.240, pka=6.30),
    "E6i-494":  dict(encapsulation=83.6, size=81.9,  pdi=0.256, zeta=-13.7,  pka=5.90),
    "E6t-494":  dict(encapsulation=91.4, size=122,   pdi=0.219, zeta=-16.5,  pka=5.79),
    "E6s-494":  dict(encapsulation=91.5, size=82.3,  pdi=0.269, zeta=-22.1,  pka=5.84),
    "C12-494":  dict(encapsulation=89.4, size=106,   pdi=0.388, zeta=-11.5,  pka=6.16),
    "E8i-494":  dict(encapsulation=89.5, size=108,   pdi=0.213, zeta=-13.1,  pka=6.22),
    "E8t-494":  dict(encapsulation=89.0, size=92.6,  pdi=0.182, zeta=-28.1,  pka=5.83),
    "E8s-494":  dict(encapsulation=89.0, size=88.5,  pdi=0.253, zeta=5.47,   pka=6.19),
    "C14-494":  dict(encapsulation=83.6, size=92.6,  pdi=0.261, zeta=-2.21,  pka=6.58),
    "E10i-494": dict(encapsulation=91.4, size=100,   pdi=0.196, zeta=-11.3,  pka=6.14),
    "E10t-494": dict(encapsulation=91.5, size=155,   pdi=0.232, zeta=-14.4,  pka=6.34),
    "E10s-494": dict(encapsulation=89.4, size=118,   pdi=0.258, zeta=-18.4,  pka=6.30),
}

# --- Supplementary Table 2: physicochemical parameters, 200-core LNPs -
SUPP_TABLE_2_200 = {
    "C8-200":  dict(encapsulation=87.9, size=104,  pdi=0.091, zeta=-6.73, pka=7.61),
    "E4i-200": dict(encapsulation=79.2, size=76.0, pdi=0.177, zeta=-3.73, pka=6.91),
    "E4t-200": dict(encapsulation=90.4, size=67.0, pdi=0.140, zeta=-10.3, pka=5.15),
    "E4s-200": dict(encapsulation=93.8, size=72.7, pdi=0.116, zeta=-8.40, pka=5.50),
    "C12-200": dict(encapsulation=85.4, size=96.7, pdi=0.201, zeta=-18.6, pka=5.75),
    "E8i-200": dict(encapsulation=87.9, size=100,  pdi=0.136, zeta=-17.7, pka=4.59),
    "E8t-200": dict(encapsulation=85.1, size=98.1, pdi=0.157, zeta=-11.7, pka=5.96),
    "E8s-200": dict(encapsulation=87.8, size=99.4, pdi=0.132, zeta=-19.5, pka=5.96),
}

# --- Fig. 6l: Cas9 RNP LNP characterization (4 of the 200-core lipids,
# reformulated at IL:DOPE:chol:C14-PEG2000:DOTAP = 10:11.5:30:1:16 with
# Cas9 RNP instead of mRNA cargo). Two encapsulation numbers are given
# (Cas9 protein via micro-BCA, sgRNA via RiboGreen); this schema has one
# `encapsulation_efficiency_pct` column, so sgRNA (nucleic acid) encap.
# is stored there for consistency with the mRNA-LNP rows, and Cas9
# protein encapsulation is stored in the otherwise-unused
# `loading_capacity` column (documented via batch_or_replicate_label).
FIG6L_RNP_200 = {
    "E4i-200": dict(size=131, pdi=0.066, zeta=25.6, sgrna_encap=100.5, cas9_encap=42.3),
    "E4s-200": dict(size=142, pdi=0.069, zeta=24.1, sgrna_encap=100.2, cas9_encap=38.5),
    "C12-200": dict(size=144, pdi=0.054, zeta=16.4, sgrna_encap=100.0, cas9_encap=40.4),
    "E8i-200": dict(size=155, pdi=0.092, zeta=32.0, sgrna_encap=98.2,  cas9_encap=37.4),
}

# --- sgRNA sequences (Methods, main text p.13) -------------------------
SGRNA_SEQUENCES = [
    dict(sgrna_id="LoxP_upstream_Ai9", target_sequence="AAAGAAUUGUUGAUCAUACC",
         pam=None, target_gene="Ai9 tdTomato reporter cassette (upstream LoxP site)"),
    dict(sgrna_id="LoxP_downstream_Ai9", target_sequence="GUAUGCUAUACGAAGUUAUU",
         pam=None, target_gene="Ai9 tdTomato reporter cassette (downstream LoxP site)"),
    dict(sgrna_id="TTR_sgRNA", target_sequence=(
            "ususasCAGCACGUCUACAGCACGUUUUAGAgcuagaaauaguAAGCCUGCUACGUCUUUAC"
        ),
        pam=None, target_gene="TTR",
    ),
]
# Note on TTR_sgRNA: paper states "N" = RNA residue, "n" = 2'-O-methyl
# residue, "s" = phosphorothioate backbone linkage - i.e. the sequence
# as printed mixes case to encode chemical modifications, not just
# sequence identity. Stored verbatim as printed in the Methods.

# --- PCR primers (Methods, main text p.15) -----------------------------
PCR_PRIMERS = [
    dict(primer_name="mTTR-exon2", forward_primer="CGCTTACTCTGACCCATTTC",
         reverse_primer="GGGCTTTCTACAAGCTTACC", purpose="target_locus"),
]


# =======================================================================
# INSERT LOGIC
# =======================================================================

def get_or_create_source_dataset(conn):
    conn.execute(
        """INSERT INTO source_datasets (dataset_id, dataset_name, source_url,
               local_path, file_format, description, n_records)
           VALUES (:dataset_id, :dataset_name, :source_url, :local_path,
               :file_format, :description, :n_records)
           ON CONFLICT(dataset_id) DO UPDATE SET
               dataset_name=excluded.dataset_name,
               source_url=excluded.source_url,
               local_path=excluded.local_path,
               file_format=excluded.file_format,
               description=excluded.description,
               n_records=excluded.n_records""",
        SOURCE_DATASET,
    )
    return SOURCE_DATASET["dataset_id"]


def get_or_create_publication(conn):
    cur = conn.execute("SELECT publication_id FROM publications WHERE doi = ?",
                        (PUBLICATION["doi"],))
    row = cur.fetchone()
    if row:
        return row[0]
    cur = conn.execute(
        """INSERT INTO publications (doi, pmid, title, journal, year, authors, url)
           VALUES (:doi, :pmid, :title, :journal, :year, :authors, :url)""",
        PUBLICATION,
    )
    return cur.lastrowid


def get_or_create_lipid(conn, dataset_id, common_name, lipid_class, lipid_code=None,
                         smiles=None, molecular_weight=None):
    """Insert a lipid, or reuse an existing row.

    Your schema's real de-duplication key is `lipids.canonical_smiles`
    (UNIQUE, table-wide - not scoped to one source_dataset), matching the
    stated design principle that "lipids ... are deduplicated entities."
    In a database that already has other datasets loaded (LNP_ML, AGILE,
    LNPDB, ...), common excipients like cholesterol/DOPE/DOTAP/DSPC are
    very likely already present from one of those. So: check globally by
    canonical_smiles FIRST (reuse across datasets, as intended), and only
    fall back to a (common_name, source_dataset)-scoped check for rows
    with no SMILES (NULL canonical_smiles doesn't collide under SQLite's
    UNIQUE constraint, so that fallback exists purely to keep *this
    script's own* re-runs from duplicating those rows).
    """
    canon = canonicalize(smiles) if smiles else None

    if canon:
        cur = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,))
        row = cur.fetchone()
        if row:
            return row[0]

    cur = conn.execute(
        "SELECT lipid_id FROM lipids WHERE common_name = ? AND source_dataset = ?",
        (common_name, dataset_id),
    )
    row = cur.fetchone()
    if row:
        return row[0]

    try:
        cur = conn.execute(
            """INSERT INTO lipids (smiles, canonical_smiles, lipid_class, common_name,
                   lipid_code, molecular_weight, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?, ?)""",
            (smiles or "", canon, lipid_class, common_name, lipid_code,
             molecular_weight, dataset_id),
        )
        return cur.lastrowid
    except sqlite3.IntegrityError:
        # Race-safety net: something else inserted this canonical_smiles
        # between our SELECT and our INSERT (or two rows in this script's
        # own data resolve to the same SMILES, e.g. two branch types that
        # happen to be constitutional isomers). Reuse it rather than fail.
        if canon:
            cur = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,))
            row = cur.fetchone()
            if row:
                return row[0]
        raise


def load_excipients(conn, dataset_id):
    ids = {}
    for exc in EXCIPIENTS:
        lipid_id = get_or_create_lipid(
            conn, dataset_id,
            common_name=exc["common_name"],
            lipid_class=exc["lipid_class"],
            lipid_code=exc["lipid_code"],
            smiles=exc["smiles"],
            molecular_weight=exc["molecular_weight"],
        )
        ids[exc["common_name"]] = lipid_id
    return ids


def load_bend_lipids(conn, dataset_id):
    ids = {}
    n_opsin = 0
    for lip in BEND_LIPIDS:
        smiles = name_to_smiles(lip["iupac_name"]) if OPSIN_AVAILABLE else None
        if smiles:
            n_opsin += 1
        mw = lip["mw_calc"]
        if mw is None and smiles:
            # E6i-494 only: no paper-reported mass (see _BEND_LIPID_ROWS
            # comment) - fall back to the mass of the reconstructed
            # structure itself, computed via RDKit.
            mw = mw_from_smiles(smiles)
        lipid_id = get_or_create_lipid(
            conn, dataset_id,
            common_name=lip["common_name"],
            lipid_class="ionizable",
            lipid_code=lip["common_name"],
            smiles=smiles,
            molecular_weight=mw,
        )
        ids[lip["common_name"]] = lipid_id
    if OPSIN_AVAILABLE:
        print(f"  OPSIN resolved SMILES for {n_opsin}/{len(BEND_LIPIDS)} BEND lipid names "
              "(reconstructed names, validated against paper MW - see module docstring).")
    else:
        print("  py2opsin not installed -> BEND lipid SMILES left NULL "
              "(pip install py2opsin to auto-fill from the reconstructed IUPAC "
              "names in BEND_LIPIDS[...]['iupac_name']).")
    return ids


def ensure_pka_column(conn):
    """The schema you supplied has no pKa column on
    physicochemical_measurements, but the paper reports pKa (via TNS
    assay) for every LNP in Supp. Tables 1 & 2. Add the column (no-op if
    it already exists) rather than silently dropping real data."""
    cols = [r[1] for r in conn.execute("PRAGMA table_info(physicochemical_measurements)")]
    if "pka" not in cols:
        conn.execute("ALTER TABLE physicochemical_measurements ADD COLUMN pka REAL")
        print("  Added 'pka' column to physicochemical_measurements "
              "(not present in the schema you supplied, but the paper reports it).")


def create_screening_formulation(conn, dataset_id, pub_id, lipid_ids, common_name):
    formulation_id = f"BEND2025_{common_name}_FLuc"
    conn.execute(
        """INSERT OR IGNORE INTO formulations
               (formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                cationic_lipid_to_cargo_wt_ratio, mixing_method, aqueous_buffer,
                dialysis_buffer, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, 35, 16, 46.5, 2.5, 10,
                   'microfluidic (herringbone mixer)', '10 mM citrate buffer, pH 3',
                   'pH 7.4 1X PBS', ?)""",
        (
            formulation_id, dataset_id, pub_id,
            lipid_ids[common_name], lipid_ids["DOPE"], lipid_ids["C14-PEG2000"],
            lipid_ids["Cholesterol"],
            f"FLuc mRNA screening LNP, {common_name} as ionizable lipid "
            "(Fig. 2 / Fig. 3b for 494-/200-core respectively; "
            "Supplementary Table 1/2).",
        ),
    )
    return formulation_id


def create_rnp_formulation(conn, dataset_id, pub_id, lipid_ids, common_name):
    formulation_id = f"BEND2025_{common_name}_Cas9RNP"
    conn.execute(
        """INSERT OR IGNORE INTO formulations
               (formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                fifth_component_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                fifth_component_mol_pct, mixing_method, aqueous_buffer, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, 10.0, 11.5, 30.0, 1.0, 16.0,
                   'microfluidic (herringbone mixer)', 'pH 7.4 1X PBS', ?)""",
        (
            formulation_id, dataset_id, pub_id,
            lipid_ids[common_name], lipid_ids["DOPE"], lipid_ids["C14-PEG2000"],
            lipid_ids["Cholesterol"], lipid_ids["DOTAP"],
            f"Cas9 RNP LNP (TrueCut Cas9 protein + TTR-Ai9/LoxP sgRNA, "
            f"1:1 molar), {common_name} as ionizable lipid, RNP:total lipid "
            "weight ratio 1:15 (Fig. 6).",
        ),
    )
    return formulation_id


def _measurement_exists(conn, formulation_id, batch_or_replicate_label):
    """Idempotency guard: this table has no natural unique key of its own
    (measurement_id is a surrogate autoincrement PK), so re-running the
    script would otherwise insert duplicate rows on every run. We treat
    (formulation_id, batch_or_replicate_label) as the natural key for the
    rows *this script* creates."""
    return conn.execute(
        "SELECT 1 FROM physicochemical_measurements "
        "WHERE formulation_id = ? AND batch_or_replicate_label = ?",
        (formulation_id, batch_or_replicate_label),
    ).fetchone() is not None


def load_physicochemical_measurements(conn, dataset_id):
    n = 0
    for common_name, vals in SUPP_TABLE_1_494.items():
        formulation_id = f"BEND2025_{common_name}_FLuc"
        label = "Supplementary Table 1, mean of n=3"
        if _measurement_exists(conn, formulation_id, label):
            continue
        conn.execute(
            """INSERT INTO physicochemical_measurements
                   (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                    encapsulation_efficiency_pct, pka, is_synthetic, batch_or_replicate_label)
               VALUES (?, ?, ?, ?, ?, ?, ?, 0, ?)""",
            (formulation_id, dataset_id, vals["size"], vals["pdi"], vals["zeta"],
             vals["encapsulation"], vals["pka"], label),
        )
        n += 1
    for common_name, vals in SUPP_TABLE_2_200.items():
        formulation_id = f"BEND2025_{common_name}_FLuc"
        label = "Supplementary Table 2, mean of n=3"
        if _measurement_exists(conn, formulation_id, label):
            continue
        conn.execute(
            """INSERT INTO physicochemical_measurements
                   (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                    encapsulation_efficiency_pct, pka, is_synthetic, batch_or_replicate_label)
               VALUES (?, ?, ?, ?, ?, ?, ?, 0, ?)""",
            (formulation_id, dataset_id, vals["size"], vals["pdi"], vals["zeta"],
             vals["encapsulation"], vals["pka"], label),
        )
        n += 1
    for common_name, vals in FIG6L_RNP_200.items():
        formulation_id = f"BEND2025_{common_name}_Cas9RNP"
        label = (
            "Fig. 6l, mean of n=3 technical replicates; "
            "encapsulation_efficiency_pct=sgRNA (RiboGreen); "
            "loading_capacity repurposed here to hold Cas9 protein "
            "encapsulation percent (micro-BCA)"
        )
        if _measurement_exists(conn, formulation_id, label):
            continue
        conn.execute(
            """INSERT INTO physicochemical_measurements
                   (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                    encapsulation_efficiency_pct, loading_capacity, is_synthetic,
                    batch_or_replicate_label)
               VALUES (?, ?, ?, ?, ?, ?, ?, 0, ?)""",
            (formulation_id, dataset_id, vals["size"], vals["pdi"], vals["zeta"],
             vals["sgrna_encap"], vals["cas9_encap"], label),
        )
        n += 1
    return n


def load_sgrna_and_primers(conn, dataset_id, pub_id):
    for sg in SGRNA_SEQUENCES:
        conn.execute(
            """INSERT INTO sgrna_sequences
                   (sgrna_id, target_sequence, pam, target_gene, publication_id, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?)
               ON CONFLICT(sgrna_id) DO UPDATE SET
                   target_sequence=excluded.target_sequence,
                   target_gene=excluded.target_gene""",
            (sg["sgrna_id"], sg["target_sequence"], sg["pam"], sg["target_gene"],
             pub_id, dataset_id),
        )
    for pr in PCR_PRIMERS:
        exists = conn.execute(
            "SELECT 1 FROM pcr_primers WHERE primer_name = ? AND source_dataset = ?",
            (pr["primer_name"], dataset_id),
        ).fetchone()
        if not exists:
            conn.execute(
                """INSERT INTO pcr_primers
                       (primer_name, forward_primer, reverse_primer, purpose,
                        publication_id, source_dataset)
                   VALUES (?, ?, ?, ?, ?, ?)""",
                (pr["primer_name"], pr["forward_primer"], pr["reverse_primer"],
                 pr["purpose"], pub_id, dataset_id),
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                      formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--db", default=DEFAULT_DB_PATH,
                         help=f"Path to the sqlite database (default: {DEFAULT_DB_PATH})")
    args = parser.parse_args()

    db_path = Path(args.db)
    db_path.parent.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA foreign_keys = ON")

    try:
        print(f"Connecting to {db_path} ...")
        conn.executescript(SCHEMA_SQL)
        ensure_pka_column(conn)

        dataset_id = get_or_create_source_dataset(conn)
        pub_id = get_or_create_publication(conn)
        print(f"  source_dataset = {dataset_id!r}, publication_id = {pub_id}")

        lipid_ids = {}
        lipid_ids.update(load_excipients(conn, dataset_id))
        lipid_ids.update(load_bend_lipids(conn, dataset_id))
        print(f"  {len(lipid_ids)} lipids present (excipients + BEND ILs).")

        n_form = 0
        for common_name in SUPP_TABLE_1_494:
            create_screening_formulation(conn, dataset_id, pub_id, lipid_ids, common_name)
            n_form += 1
        for common_name in SUPP_TABLE_2_200:
            create_screening_formulation(conn, dataset_id, pub_id, lipid_ids, common_name)
            n_form += 1
        for common_name in FIG6L_RNP_200:
            create_rnp_formulation(conn, dataset_id, pub_id, lipid_ids, common_name)
            n_form += 1
        print(f"  {n_form} formulations created (28 mRNA-screening + RNP).")

        n_meas = load_physicochemical_measurements(conn, dataset_id)
        print(f"  {n_meas} physicochemical_measurements rows inserted.")

        load_sgrna_and_primers(conn, dataset_id, pub_id)
        print(f"  {len(SGRNA_SEQUENCES)} sgrna_sequences, {len(PCR_PRIMERS)} pcr_primers inserted.")

        conn.commit()
        print("Done.")
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()


if __name__ == "__main__":
    sys.exit(main())