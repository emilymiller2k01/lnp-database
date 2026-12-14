#!/usr/bin/env python3
"""
load_kim_2024_cas13a_lnp.py
=============================

Loads ADDITIONAL data from:

    Kim, B., Seo, H.W., Lee, K., Yong, D., Park, Y.K., Lee, Y., Lee, S.,
    Kim, D.-W., Kim, D., Ryu, C.-M. "Lipid Nanoparticle-Mediated
    CRISPR-Cas13a Delivery for the Control of Bacterial Infection."
    Advanced Healthcare Materials 2025, 14, 2403281.
    https://doi.org/10.1002/adhm.202403281

into your unified LNP sqlite database, on top of what's already there.

*** THIS DATASET IS ALREADY PARTIALLY LOADED - READ THIS FIRST ***
------------------------------------------------------------------
Your database already has a `crispr_cas13a_lnp` source dataset (515
formulations) from an earlier bulk CSV import (07_populate_crispr_cas13a.py)
that decoded this paper's Supplementary Table S1 - the 511-LNP random-
combination screening library - into `formulations` rows keyed by the
table's own naming-scheme string as formulation_id (e.g.
"p6'12A1-10-30:25:10:2-3(4)"), with lipids matched by name only
(smiles = "UNKNOWN:<name>" placeholders for anything not already in the
DB) and cationic lipid stuffed into `fifth_component_lipid_id`.

That earlier import loaded FORMULATION COMPOSITION ONLY - no screening
OUTCOME values (the Figure 2B/S1 EGFP+ CFU counts), no physicochemical
characterization, no downstream antibacterial-efficacy data, and no
sgRNA/primer sequences. This script is scoped to NOT touch the 511-LNP
screening library at all (per your instruction) and instead adds
everything else the paper reports:
  - Real, literature-validated SMILES for DODMA, DOTAP, and DOPE. In
    practice DOTAP/DOPE/Cholesterol/C14-PEG2000 are usually already
    defined with real structures by load_bend_lnp_2025.py (run that
    first) and get reused as-is; DODMA is new to this project. If any
    of these DO already exist in your DB only as the old bulk import's
    'UNKNOWN:<name>' placeholder, this script upgrades that row's
    smiles/canonical_smiles/molecular_weight IN PLACE (same lipid_id,
    so every existing formulation row that references it automatically
    benefits - no FK repointing needed or attempted).
  - Physicochemical characterization, screening/efficacy experiments,
    and sgRNA/primer sequences, all attached to the two named lead LNPs
    (LNP 470, LNP 496) and to non-screening experiments/species/isolates
    that don't correspond to Table S1 rows at all.

FORMULATION-ID RESOLUTION FOR LNP 470 / LNP 496: Cross-referencing
Table S1 (LNP number -> code) against Figure 2C's stated LNP 496
composition (DODMA:DOTAP:Chol:DOPE:PEG-lipid = 30:25:33:10:2 mol%) and
Figure 3B's stated PEG-lipid identities (C14-PEG MW2K for LNP 470,
DSPE-PEG-Mannose MW5K for LNP 496) gives:
    LNP 470 -> code "p6'12A1-10-30:25:10:2-3(4)"   (row 470)
    LNP 496 -> code "p6'12A9-10-30:25:10:2-3(4)"   (row 496)
(lipid codes: 6=DODMA, 12=DOTAP, A=DOPE, 1=C14-PEG MW2K, 9=DSPE-PEG-
mannose MW5K - all decoded from Table S1 section A). This script tries
to attach its new physicochemical/experiment rows to EXISTING
formulation rows under these exact codes first (so they land on the
same rows the old bulk import created); if no row is found under that
exact string (a real risk - I can't inspect your live database from
here to confirm the CSV's code column matched Table S1's formatting
byte-for-byte, e.g. the apostrophe/punctuation could differ), it falls
back to creating a fresh row under a clearly-different id
("Kim2024_LNP470" / "Kim2024_LNP496") with proper lipid chemistry, and
prints a warning so you can check for a near-duplicate. Check the
printed output when you run this.

WHAT THIS SCRIPT LOADS
-----------------------
  1. source_dataset - updates the EXISTING `crispr_cas13a_lnp` row's
     description (richer) rather than creating a second dataset id for
     the same paper. publication row reused via DOI lookup.
  2. lipids - DODMA, DOTAP, DOPE with real SMILES (literature structures,
     cross-checked against known MW: DOPE 744.03, DOTAP-chloride 698.5,
     DODMA 620.1 - all matched by RDKit-computed MW to within rounding).
     Cholesterol reused. C14-PEG(MW2K) and DSPE-PEG-Mannose(MW5K) stored
     name-only (same placeholder policy as every PEG lipid in every
     prior loader in this project - polydisperse PEG chain length makes
     a single exact SMILES not meaningfully canonical anyway).
  3. formulations - LNP 470 and LNP 496 (see resolution note above).
  4. physicochemical_measurements - Figure 3C's exact table (z-average
     size, PDI, zeta potential, encapsulation efficiency, n=5) for both
     LNPs - the one clean, exact-number source in this paper.
  5. experiments - a deliberately-scoped subset (see exclusions below):
       - LNP 496's screening delivery result (exact text-stated value,
         14520 CFU/mL) and both LNPs' PMB-dependence (Figure 3D, chart-
         estimated at 0/1/1.5/2 ug/mL PMB).
       - Species panel (Figure 4A): one representative CFU/mL value per
         species at the 1 ug/mL LNP-helper condition, for the 6 species
         tested (Gram-negative: Shigella/Citrobacter/Klebsiella/
         Salmonella; Gram-positive: Bacillus/Staphylococcus).
       - Human cell-line safety/delivery (Figure 4B/C): viability % and
         relative EGFP intensity for LNP470/LNP496/Moderna-LNP/Control
         in HEK293T and HeLa.
       - Clinical-isolate delivery (Figure 5B/C): CFU/mL for LNP470 vs
         LNP496 across 10 clinical isolates + BW25113 (2 ug/mL PMB), and
         isolate no. 23's response to different LNP-helper types/doses
         (PMB, PA108, AMP2).
       - Antibacterial efficacy (Figure 6C, exact text-stated values):
         isolate no. 23 bacterial killing, LNP496-Cas13a vs LNP496-
         Cas13a-gRNA (2020 vs 480 CFU/mL).
       - In vivo survival (Figure 6D-F, text-stated exact values where
         given, chart-estimated where the text only gives a range):
         Galleria mellonella (48h, PMB(+)+LNP496-Cas13a-gRNA = 40%
         exact) and mouse (80h, LNP496-Cas13a = 10%, LNP496-Cas13a-gRNA
         = 70%, both exact).
  6. sgrna_sequences - one row for the 16S rRNA (universal bacterial)
     target spacer, derived from the crRNA-16s-s cloning-oligo sense
     strand (see docstring note on the primer table).
  7. pcr_primers - the 4 primer/oligo pairs given in the supplementary
     Word doc's Table 1: the two crRNA-16s cloning oligos (used to build
     the gRNA-expression plasmid, BsmBI-style overhangs) and the two
     Cas13a-spacer detection primers (used to confirm successful
     cloning).

WHAT THIS SCRIPT DELIBERATELY DOES **NOT** LOAD
-------------------------------------------------
* The 511-LNP screening library itself (Table S1 + Figure 2A/B/S1's
  EGFP+ CFU counts per LNP number) - per your instruction, this is
  assumed already covered by the existing `crispr_cas13a_lnp` bulk
  import; re-decoding it here would risk duplicating up to 511 rows I
  can't verify against your live database from this session.
* Figure 2D (zeta potential / delivery vs DODMA:DOTAP molar ratio,
  ~5-6 points): these are DIFFERENT formulation codes from LNP470/496
  (varying the DOTAP mol% away from 25%) that I have not decoded exact
  Table S1 codes for - out of scope without doing that decoding work.
* Figure 5A's 15 individual Galleria survival curves (per clinical
  isolate virulence characterization, before any LNP treatment): 15
  small multi-panel plots is more precision than I can reliably read
  off a rendered chart. The paper's own summary claim - "12 of 15
  isolates exhibited higher virulence than E. coli BW25113" - is
  preserved as a note instead of forcing 15 individual numbers I'm not
  confident in.
* Figure S1-S5 (screening titration for LNP1-460, solvent/rheology
  effects, surviving-fraction/total-cell-count controls, RNA yield/
  purity after Cas13a treatment): supporting/control data for claims
  already captured via the headline figures above, not additional
  formulation-performance data points.
* Antibiotic-resistance profiling of the 15 clinical isolates (Figure
  S7's AmpR/CmR/KanR pattern) and the pAD123::INR7/pKLC21 plasmid maps:
  strain/plasmid metadata, not formulation or outcome data - your schema
  has no strain/plasmid reference table to put this in.

Usage
-----
    python3 load_kim_2024_cas13a_lnp.py                       # default DB path
    python3 load_kim_2024_cas13a_lnp.py --db /path/to/lnp.db  # override path

Idempotent: safe to re-run.
"""

import argparse
import sqlite3
import sys
from pathlib import Path

DEFAULT_DB_PATH = "/home/em3g20/lnp/lnp.db"


# =======================================================================
# Optional: RDKit canonicalization/MW (no OPSIN needed here - all three
# new lipids below are given as hand-built literature SMILES, not names
# to resolve).
# =======================================================================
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
# DATA: source_dataset (updates the EXISTING row) / publication
# =======================================================================

DATASET_ID = "crispr_cas13a_lnp"  # matches the existing bulk-imported dataset

SOURCE_DATASET_UPDATE = {
    "dataset_id": DATASET_ID,
    "dataset_name": "LNP-Mediated CRISPR-Cas13a Bacterial Delivery Dataset (Kim et al. 2024/2025)",
    "source_url": "https://doi.org/10.1002/adhm.202403281",
    "local_path": (
        "511-LNP screening library (Table S1) loaded separately via "
        "07_populate_crispr_cas13a.py; this script adds physicochemical "
        "characterization, antibacterial efficacy, and sequence data for "
        "the 2 lead LNPs (470, 496) plus the species/clinical-isolate "
        "panels and in vivo survival data - see load_kim_2024_cas13a_lnp.py "
        "module docstring for the full inclusion/exclusion list."
    ),
    "file_format": "csv+pdf+docx+pdf(table)",
    "description": (
        "Screening of 511 random-combination LNPs identified LNP 470 "
        "(DODMA:DOTAP:Chol:DOPE:C14-PEG2K = 30:25:33:10:2 mol%) and LNP "
        "496 (same ratio, DSPE-PEG-Mannose5K instead of C14-PEG) as the "
        "two most efficient at delivering plasmid DNA into E. coli. "
        "LNP-encapsulated Cas13a/gRNA (targeting 16S rRNA) killed "
        "bacteria non-specifically via collateral ssRNA cleavage, and "
        "controlled Escherichia fergusonii infection in both Galleria "
        "mellonella (40% survival at 48h vs 0% for untreated) and mouse "
        "(70% survival at 80h) models when combined with the membrane-"
        "disrupting 'LNP-helper' polymyxin B. This is the closest "
        "existing precedent in the DB for LNP-RNP/Cas-effector delivery "
        "to bacteria (aim-4/AMR thesis angle) rather than mammalian "
        "cells."
    ),
    "n_records": 511,
}

PUBLICATION = {
    "doi": "10.1002/adhm.202403281",
    "pmid": None,
    "title": "Lipid Nanoparticle-Mediated CRISPR-Cas13a Delivery for the Control of Bacterial Infection",
    "journal": "Advanced Healthcare Materials",
    "year": 2025,
    "authors": "Kim B, Seo HW, Lee K, Yong D, Park YK, Lee Y, Lee S, Kim DW, Kim D, Ryu CM",
    "url": "https://doi.org/10.1002/adhm.202403281",
}


# =======================================================================
# DATA: lipids
# =======================================================================
# Literature structures (hand-built, not from OPSIN - these are common
# named lipids, not IUPAC-named novel compounds). MW cross-checked
# against known literature values:
#   DOPE:  calc 744.05 vs lit. 744.03  (1,2-dioleoyl-sn-glycero-3-PE)
#   DOTAP: calc 698.56 vs lit. ~698.5  (chloride salt, as supplied/used)
#   DODMA: calc 620.10 vs lit. 620.1   (1,2-dioleyloxy-3-dimethylaminopropane)
NEW_LIPID_SPECS = {
    "DODMA": dict(
        aliases=["DODMA"],
        common_name="DODMA", lipid_class="ionizable", lipid_code="104162-47-2",
        smiles="CCCCCCCC/C=C\\CCCCCCCCOC[C@H](CN(C)C)OCCCCCCCC/C=C\\CCCCCCCC",
        molecular_weight=620.10,
    ),
    "DOTAP": dict(
        aliases=["DOTAP"],
        common_name="DOTAP", lipid_class="cationic", lipid_code="132172-61-3",
        smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OC[C@H](OC(=O)CCCCCCC/C=C\\CCCCCCCC)C[N+](C)(C)C.[Cl-]",
        molecular_weight=698.54,
    ),
    "DOPE": dict(
        aliases=["DOPE"],
        common_name="DOPE", lipid_class="helper", lipid_code="4004-05-1",
        smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OC[C@H](COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC",
        molecular_weight=744.03,
    ),
}

# Reused (existing definitions preferred; fallback if genuinely absent).
REUSED_LIPID_SPECS = {
    "Cholesterol": dict(
        aliases=["Cholesterol", "CHOL"],
        common_name="Cholesterol", lipid_class="sterol", lipid_code="57-88-5",
        smiles="CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
        molecular_weight=386.65,
    ),
}

# PEG lipids: name-only, same policy as every PEG lipid in every prior
# loader (DMG-PEG2000, ALC-0159 etc all stored smiles=None - a single
# exact SMILES isn't meaningfully canonical for a polydisperse PEG chain
# anyway). Structures ARE drawn in Figure 3B but not reduced to a formula.
PEG_LIPID_SPECS = {
    "C14-PEG2000": dict(
        aliases=["C14-PEG2000", "C14-PEG", "C14-PEG MW2K"],
        common_name="C14-PEG2000", lipid_class="peg", lipid_code=None,
        smiles=None, molecular_weight=2000.0,
    ),
    "DSPE-PEG-Mannose5K": dict(
        aliases=["DSPE-PEG-Mannose (MW 5000)", "DSPE-PEG-Mannose5K", "DSPE-PEG-Mannose", "DSPE-PEG-Mannose MW5K"],
        common_name="DSPE-PEG-Mannose (MW 5000)", lipid_class="peg", lipid_code=None,
        smiles=None, molecular_weight=5000.0,
    ),
}


# =======================================================================
# DATA: formulation composition (Figure 2C, confirmed by Table S1 code
# decoding - see module docstring)
# =======================================================================
_MOLAR = dict(ionizable_mol_pct=30, cationic_mol_pct=25, helper_mol_pct=10,
              sterol_mol_pct=33, peg_mol_pct=2)
_MIXING = "Rapid hand mixing (96-multiwell plate); random lipid combination screen (Table S1)"
_AQUEOUS = "pAD123::INR7 plasmid (AmpR, constitutive EGFP) in citrate buffer, per-well plasmid weight varies by code (Table S1 'Plasmid Weight' suffix)"

_CANDIDATE_CODES = {
    "L470": "p6'12A1-10-30:25:10:2-3(4)",
    "L496": "p6'12A9-10-30:25:10:2-3(4)",
}
_FALLBACK_IDS = {
    "L470": "Kim2024_LNP470",
    "L496": "Kim2024_LNP496",
}
_PEG_KEY = {"L470": "C14-PEG2000", "L496": "DSPE-PEG-Mannose5K"}
_NOTES = {
    "L470": (
        "LNP 470 - one of the two most efficient plasmid-delivery LNPs "
        "from the 511-LNP screen (Table S1 row 470). DODMA(ionizable):"
        "DOTAP(cationic):Cholesterol:DOPE(helper):C14-PEG2000 = "
        "30:25:33:10:2 mol% (Figure 2C/3B). Lower plasmid-delivery "
        "efficiency than LNP 496 (differs only in PEG-lipid identity)."
    ),
    "L496": (
        "LNP 496 - the lead plasmid-delivery LNP from the 511-LNP screen "
        "(Table S1 row 496; same composition as LNP 470 but with DSPE-"
        "PEG-Mannose5K instead of C14-PEG2000). Mannose surface exposure "
        "is hypothesized (citing prior FimH-lectin literature) to "
        "enhance E. coli uptake - average delivery 14520 CFU/mL "
        "(Figure 2B/2C), the paper's headline in vitro result. Used for "
        "essentially all downstream antibacterial-efficacy work "
        "(Figures 4-6)."
    ),
}


# =======================================================================
# INSERT LOGIC
# =======================================================================

def update_source_dataset(conn):
    conn.execute(
        """INSERT INTO source_datasets (dataset_id, dataset_name, source_url,
               local_path, file_format, description, n_records)
           VALUES (:dataset_id, :dataset_name, :source_url, :local_path,
               :file_format, :description, :n_records)
           ON CONFLICT(dataset_id) DO UPDATE SET
               dataset_name=excluded.dataset_name, source_url=excluded.source_url,
               local_path=excluded.local_path, file_format=excluded.file_format,
               description=excluded.description""",
        SOURCE_DATASET_UPDATE,
    )
    return DATASET_ID


def get_or_create_publication(conn):
    cur = conn.execute("SELECT publication_id FROM publications WHERE doi = ?", (PUBLICATION["doi"],))
    row = cur.fetchone()
    if row:
        return row[0]
    cur = conn.execute(
        """INSERT INTO publications (doi, pmid, title, journal, year, authors, url)
           VALUES (:doi, :pmid, :title, :journal, :year, :authors, :url)""",
        PUBLICATION,
    )
    return cur.lastrowid


def find_existing_lipid(conn, aliases):
    placeholders = ",".join("?" for _ in aliases)
    cur = conn.execute(
        f"SELECT lipid_id FROM lipids WHERE common_name IN ({placeholders}) "
        "ORDER BY lipid_id LIMIT 1",
        aliases,
    )
    row = cur.fetchone()
    return row[0] if row else None


def get_or_create_lipid_by_canonical(conn, dataset_id, common_name, lipid_class,
                                      lipid_code, smiles, molecular_weight):
    """Returns (lipid_id, created). See load_walther_2024.py for why the
    UNIQUE-constraint fallback path also counts as a reuse, not a create."""
    canon = canonicalize(smiles) if smiles else None
    if canon:
        row = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,)).fetchone()
        if row:
            return row[0], False
    try:
        cur = conn.execute(
            """INSERT INTO lipids (smiles, canonical_smiles, lipid_class, common_name,
                   lipid_code, molecular_weight, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?, ?)""",
            (smiles or "", canon, lipid_class, common_name, lipid_code, molecular_weight, dataset_id),
        )
        return cur.lastrowid, True
    except sqlite3.IntegrityError:
        if canon:
            row = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,)).fetchone()
            if row:
                return row[0], False
        raise


def _upgrade_if_placeholder(conn, lipid_id, spec):
    """The old bulk import (07_populate_crispr_cas13a.py) stored unresolved
    lipids as smiles='UNKNOWN:<name>' with canonical_smiles=NULL (the
    schema's smiles column is NOT NULL, so it couldn't just leave it
    blank). If the row `find_existing_lipid` just matched is one of
    those placeholders AND this script has a real SMILES for the same
    lipid, upgrade it in place rather than silently leaving the
    placeholder - caught via testing against a simulated pre-existing
    bulk import, where the naive reuse-only path left DODMA/DOTAP/DOPE
    as UNKNOWN: forever despite this script "having" real structures for
    them. Returns True if it upgraded the row."""
    if not spec.get("smiles"):
        return False
    row = conn.execute("SELECT smiles, canonical_smiles FROM lipids WHERE lipid_id = ?", (lipid_id,)).fetchone()
    if row is None:
        return False
    old_smiles, old_canonical = row
    if old_canonical:  # already has a real structure - don't touch it
        return False
    if not (old_smiles or "").startswith("UNKNOWN:"):
        return False
    canon = canonicalize(spec["smiles"])
    try:
        conn.execute(
            "UPDATE lipids SET smiles = ?, canonical_smiles = ?, molecular_weight = ? WHERE lipid_id = ?",
            (spec["smiles"], canon, spec["molecular_weight"], lipid_id),
        )
    except sqlite3.IntegrityError:
        # Another row already claims this canonical_smiles (e.g. DOPE was
        # already properly loaded under a different lipid_id by some
        # other script) - leave the placeholder alone rather than crash;
        # a future loader's alias lookup should find the OTHER row first
        # next time anyway.
        return False
    return True


def load_lipids(conn, dataset_id):
    ids = {}
    n_reused, n_created, n_upgraded = 0, 0, 0
    all_specs = {**NEW_LIPID_SPECS, **REUSED_LIPID_SPECS, **PEG_LIPID_SPECS}
    for key, spec in all_specs.items():
        existing = find_existing_lipid(conn, spec["aliases"])
        if existing:
            ids[key] = existing
            if _upgrade_if_placeholder(conn, existing, spec):
                n_upgraded += 1
            else:
                n_reused += 1
            continue
        lipid_id, created = get_or_create_lipid_by_canonical(
            conn, dataset_id, common_name=spec["common_name"], lipid_class=spec["lipid_class"],
            lipid_code=spec["lipid_code"], smiles=spec["smiles"],
            molecular_weight=spec["molecular_weight"],
        )
        ids[key] = lipid_id
        if created:
            n_created += 1
        else:
            n_reused += 1
    print(f"  lipids: {n_reused} reused as-is, {n_upgraded} upgraded from an UNKNOWN: placeholder "
          f"to a real SMILES, {n_created} newly created (existing LNP470/496 formulation rows "
          f"are NOT retroactively repointed at any upgraded/new lipid id, only their own row's "
          f"smiles/canonical_smiles/molecular_weight columns change in place).")
    return ids


def resolve_formulation(conn, dataset_id, pub_id, lipid_ids, key):
    """Try the exact Table-S1-derived code first (landing on the SAME row
    the old bulk import created); fall back to a clearly-different id if
    not found, creating it fresh with proper lipid chemistry. Prints
    which path was taken."""
    candidate = _CANDIDATE_CODES[key]
    fallback = _FALLBACK_IDS[key]

    row = conn.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (candidate,)).fetchone()
    if row:
        print(f"  {key}: found existing formulation row {candidate!r} - attaching new data to it.")
        return candidate

    row = conn.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (fallback,)).fetchone()
    if row:
        print(f"  {key}: found existing formulation row {fallback!r} (from a prior run of THIS script).")
        return fallback

    print(f"  {key}: WARNING - no existing formulation row found under {candidate!r}. "
          f"Creating a new row under {fallback!r} instead. Check your database for a "
          f"near-duplicate under a differently-formatted code string from the original "
          f"bulk import.")
    conn.execute(
        """INSERT INTO formulations
               (formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                fifth_component_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                fifth_component_mol_pct,
                mixing_method, aqueous_buffer, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (
            fallback, dataset_id, pub_id,
            lipid_ids["DODMA"], lipid_ids["DOPE"], lipid_ids[_PEG_KEY[key]], lipid_ids["Cholesterol"],
            lipid_ids["DOTAP"],
            _MOLAR["ionizable_mol_pct"], _MOLAR["helper_mol_pct"], _MOLAR["sterol_mol_pct"],
            _MOLAR["peg_mol_pct"], _MOLAR["cationic_mol_pct"],
            _MIXING, _AQUEOUS, _NOTES[key],
        ),
    )
    return fallback


def load_formulations(conn, dataset_id, pub_id, lipid_ids):
    return {key: resolve_formulation(conn, dataset_id, pub_id, lipid_ids, key) for key in ("L470", "L496")}


def _measurement_exists(conn, formulation_id, batch_or_replicate_label):
    return conn.execute(
        "SELECT 1 FROM physicochemical_measurements WHERE formulation_id = ? "
        "AND batch_or_replicate_label = ?",
        (formulation_id, batch_or_replicate_label),
    ).fetchone() is not None


def _insert_measurement(conn, dataset_id, formulation_id, size_nm, pdi, zeta, encaps, label):
    if _measurement_exists(conn, formulation_id, label):
        return 0
    conn.execute(
        """INSERT INTO physicochemical_measurements
               (formulation_id, source_dataset, size_nm, pdi,
                zeta_potential_mv, encapsulation_efficiency_pct, is_synthetic,
                batch_or_replicate_label)
           VALUES (?, ?, ?, ?, ?, ?, 0, ?)""",
        (formulation_id, dataset_id, size_nm, pdi, zeta, encaps, label),
    )
    return 1


def load_physicochemical_measurements(conn, dataset_id, formulation_ids):
    n = 0
    # Figure 3C, exact table, n=5.
    n += _insert_measurement(conn, dataset_id, formulation_ids["L470"], 134.0, 0.165, 20.5, 76.0, "Fig3C")
    n += _insert_measurement(conn, dataset_id, formulation_ids["L496"], 110.9, 0.18, 17.1, 71.0, "Fig3C")
    return n


def _experiment_exists(conn, formulation_id, value_name, delivery_target, cargo_type, dose, model_type):
    # NOTE: model_type is part of the natural key here (unlike the other
    # loaders in this project) because this script uses delivery_target
    # uniformly as "in vitro" across many genuinely-different rows -
    # model_type (species/clinical-isolate identity) is what actually
    # distinguishes them. Caught via idempotency/row-count testing: an
    # initial version without model_type in the key silently collapsed
    # e.g. all 9+2 clinical-isolate CFU rows sharing the same
    # (formulation_id, value_name, delivery_target='in vitro',
    # cargo_type, dose=2) down to far fewer rows than inserted.
    # IS/= must be chosen per-column - SQL's "col = ?" with a NULL
    # parameter is never true, which silently defeated dedup for the
    # Figure 4B/C Moderna/Control rows (formulation_id=None, since
    # they're not tied to either lead LNP) until this was caught via
    # idempotency (re-run) testing.
    formulation_clause = "formulation_id IS ?" if formulation_id is None else "formulation_id = ?"
    dose_clause = "dose IS ?" if dose is None else "dose = ?"
    model_clause = "model_type IS ?" if model_type is None else "model_type = ?"
    row = conn.execute(
        f"SELECT 1 FROM experiments WHERE {formulation_clause} AND value_name = ? "
        f"AND delivery_target = ? AND cargo_type = ? AND {dose_clause} AND {model_clause}",
        (formulation_id, value_name, delivery_target, cargo_type, dose, model_type),
    ).fetchone()
    return row is not None


def _insert_experiment(conn, dataset_id, pub_id, formulation_id, cargo_type, target_gene,
                        model_type, delivery_target, route, dose, dose_unit,
                        value_name, value, replicate_label, notes):
    if _experiment_exists(
        conn, formulation_id, value_name, delivery_target, cargo_type, dose, model_type
    ):
        return 0
    conn.execute(
        """INSERT INTO experiments
               (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                model_type, delivery_target, route_of_administration, dose, dose_unit,
                value_name, value, replicate_label, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (formulation_id, dataset_id, pub_id, cargo_type, target_gene, model_type,
         delivery_target, route, dose, dose_unit, value_name, value, replicate_label, notes),
    )
    return 1


_CARGO_PLASMID = "pAD123::INR7 plasmid (AmpR, EGFP reporter)"
_CARGO_CAS13A = "pKLC21 plasmid, Cas13a only (no gRNA)"
_CARGO_CAS13A_GRNA = "pKLC21::16s plasmid, Cas13a + gRNA (targets 16S rRNA)"


def load_experiments(conn, dataset_id, pub_id, formulation_ids):
    n = 0
    IV = "IP (intraperitoneal)"

    # --- Figure 2B/2C (text-exact) + Figure 3D (chart-estimated PMB
    # dependence, both LNPs, 0/1/1.5/2 ug/mL). LNP496's 1.5 ug/mL point
    # uses the text-exact value (14520) instead of a chart-read.
    PMB_DELIVERY = {
        "L470": {0: 4800, 1: 5200, 1.5: 4800, 2: 3200},
        "L496": {0: 3800, 1: 7500, 1.5: 14520, 2: 5800},
    }
    for code, doses in PMB_DELIVERY.items():
        for pmb, val in doses.items():
            is_exact = code == "L496" and pmb == 1.5
            n += _insert_experiment(
                conn, dataset_id, pub_id, formulation_ids[code], _CARGO_PLASMID, "EGFP (reporter)",
                "E. coli BW25113", "in vitro", None, pmb, "ug/mL PMB (LNP-helper) pretreatment",
                "Viable EGFP+ cells (CFU/mL) - Fig2B/3D PMB dose-response", val, "n=3",
                ("Figure 2B/2C; text-exact value ('average number of bacterial cells that "
                 "received the plasmid was 14520 CFU/mL')." if is_exact else
                 "Figure 3D, chart-estimated."),
            )

    # --- Figure 4A: species panel, 1 ug/mL LNP-helper condition, LNP496.
    SPECIES_CFU = {
        "Shigella sonnei": 4300, "Citrobacter freundii": 1900,
        "Klebsiella pneumoniae": 1500, "Salmonella Typhimurium": 0,
        "Bacillus subtilis": 0, "Staphylococcus aureus": 0,
    }
    for species, val in SPECIES_CFU.items():
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids["L496"], _CARGO_PLASMID, "EGFP (reporter)",
            species, "in vitro", None, 1, "ug/mL LNP-helper (PMB/PA108/AMP2 mix, unspecified per-species)",
            "Viable EGFP+ cells (CFU/mL) - Fig4A species panel", val, "n=3",
            "Figure 4A, chart-estimated, 1 ug/mL LNP-helper condition (of 0.1/1/10 tested).",
        )

    # --- Figure 4B/C: human cell-line safety + delivery, both LNPs +
    # Moderna benchmark + PBS control.
    HUMAN_CELL = {
        ("HEK293T", "LNP470"): dict(viab=108, egfp=400),
        ("HEK293T", "LNP496"): dict(viab=105, egfp=230),
        ("HEK293T", "Moderna"): dict(viab=110, egfp=280),
        ("HEK293T", "Control"): dict(viab=100, egfp=130),
        ("HeLa", "LNP470"): dict(viab=103, egfp=750),
        ("HeLa", "LNP496"): dict(viab=100, egfp=280),
        ("HeLa", "Moderna"): dict(viab=108, egfp=430),
        ("HeLa", "Control"): dict(viab=100, egfp=90),
    }
    for (cell_line, arm), d in HUMAN_CELL.items():
        fid = formulation_ids["L470"] if arm == "LNP470" else formulation_ids["L496"] if arm == "LNP496" else None
        cargo = "EGFP mRNA" if arm not in ("Moderna", "Control") else f"EGFP mRNA ({arm} benchmark/control)"
        n += _insert_experiment(
            conn, dataset_id, pub_id, fid, cargo, "EGFP (reporter)",
            cell_line, "in vitro", None, None, None,
            "Cell viability (%, 24h post-treatment)", d["viab"], "n=5" if arm != "Control" else "n=5",
            f"Figure 4B, chart-estimated. Arm = {arm}.",
        )
        n += _insert_experiment(
            conn, dataset_id, pub_id, fid, cargo, "EGFP (reporter)",
            cell_line, "in vitro", None, None, None,
            "Relative EGFP intensity (24h post-treatment)", d["egfp"], "n=4",
            f"Figure 4C, chart-estimated. Arm = {arm}.",
        )

    # --- Figure 5B: clinical isolate delivery, LNP470 vs LNP496, 2 ug/mL
    # PMB. Isolates read as near-zero are still recorded (a real result,
    # not missing data).
    ISOLATE_CFU = {
        3: (0, 0), 4: (0, 0), 5: (1750, 1850), 11: (0, 0), 12: (950, 500),
        16: (0, 0), 17: (1900, 2100), 23: (1900, 2450), 25: (1600, 1350),
    }
    for isolate, (v470, v496) in ISOLATE_CFU.items():
        target = f"clinical isolate no. {isolate}"
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids["L470"], _CARGO_PLASMID, "EGFP (reporter)",
            target, "in vitro", None, 2, "ug/mL PMB pretreatment",
            "Viable EGFP+ cells (CFU/mL) - Fig5B clinical isolate panel", v470, "n=3",
            "Figure 5B, chart-estimated.",
        )
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids["L496"], _CARGO_PLASMID, "EGFP (reporter)",
            target, "in vitro", None, 2, "ug/mL PMB pretreatment",
            "Viable EGFP+ cells (CFU/mL) - Fig5B clinical isolate panel", v496, "n=3",
            "Figure 5B, chart-estimated.",
        )
    n += _insert_experiment(
        conn, dataset_id, pub_id, formulation_ids["L470"], _CARGO_PLASMID, "EGFP (reporter)",
        "E. coli BW25113", "in vitro", None, 2, "ug/mL PMB pretreatment",
        "Viable EGFP+ cells (CFU/mL) - Fig5B clinical isolate panel", 2900, "n=3",
        "Figure 5B, chart-estimated (reference strain).",
    )
    n += _insert_experiment(
        conn, dataset_id, pub_id, formulation_ids["L496"], _CARGO_PLASMID, "EGFP (reporter)",
        "E. coli BW25113", "in vitro", None, 2, "ug/mL PMB pretreatment",
        "Viable EGFP+ cells (CFU/mL) - Fig5B clinical isolate panel", 3050, "n=3",
        "Figure 5B, chart-estimated (reference strain).",
    )

    # --- Figure 5C: isolate no. 23, LNP496, LNP-helper type/dose. Helper
    # name folded into value_name - concentration alone repeats across
    # different helper types (e.g. both PMB and PA108 tested at 10
    # ug/mL) so dose isn't a sufficient distinguisher here.
    HELPER_ISOLATE23 = [
        ("PMB", 0.1, 350), ("PMB", 10, 2250), ("PA108", 10, 2600), ("PA108", 100, 1900),
        ("AMP2", 10, 1650), ("AMP2", 100, 2950),
    ]
    for helper, conc, val in HELPER_ISOLATE23:
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids["L496"], _CARGO_PLASMID, "EGFP (reporter)",
            "clinical isolate no. 23", "in vitro", None, conc, f"ug/mL {helper} pretreatment",
            f"Viable EGFP+ cells (CFU/mL) - Fig5C {helper} panel", val, "n=3",
            "Figure 5C, chart-estimated.",
        )

    # --- Figure 6C: isolate no. 23 bacterial killing, LNP-Cas13a vs
    # LNP-Cas13a-gRNA (text-exact values).
    n += _insert_experiment(
        conn, dataset_id, pub_id, formulation_ids["L496"], _CARGO_CAS13A, "16S rRNA (non-specific RNase)",
        "clinical isolate no. 23", "in vitro", None, 2, "ug/mL PMB pretreatment",
        "Viable cells (CFU/mL)", 2020, "n=3",
        "Figure 6C; text-exact ('2020 and 480 CFU/mL, respectively').",
    )
    n += _insert_experiment(
        conn, dataset_id, pub_id, formulation_ids["L496"], _CARGO_CAS13A_GRNA, "16S rRNA (non-specific RNase)",
        "clinical isolate no. 23", "in vitro", None, 2, "ug/mL PMB pretreatment",
        "Viable cells (CFU/mL)", 480, "n=3",
        "Figure 6C; text-exact ('2020 and 480 CFU/mL, respectively').",
    )

    # --- Figure 6D: Galleria mellonella survival, 48h, LNP496 arms
    # (text-exact 40% for the full PMB+Cas13a+gRNA arm; others chart-
    # estimated from the same panel).
    # NOTE: PMB-pretreatment status is folded into value_name below - it's
    # the only thing distinguishing the 2nd and 3rd rows here (both are
    # LNP496-Cas13a-gRNA, same formulation/cargo/dose/model_type), caught
    # via idempotency testing the same way as the Onuma loader's week/
    # freeze-thaw/strain fixes.
    GALLERIA_48H = [
        (_CARGO_CAS13A, "PMB(+), LNP496-Cas13a", 0,
         "Figure 6D, chart-estimated (drops to 0% ~15h)."),
        (_CARGO_CAS13A_GRNA, "PMB(-), LNP496-Cas13a-gRNA", 20,
         "Figure 6D, chart-estimated (no membrane-weakening helper)."),
        (_CARGO_CAS13A_GRNA, "PMB(+), LNP496-Cas13a-gRNA", 40,
         "Figure 6D; text-exact ('survival rates of G. mellonella was 40% only when treated "
         "with PMB and LNPs delivered encoding Cas13a/gRNA together')."),
    ]
    for cargo, arm, val, note in GALLERIA_48H:
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids["L496"], cargo, "16S rRNA (non-specific RNase)",
            "Galleria mellonella (E. fergusonii isolate no. 23 infection)", "whole organism", IV,
            1, "mg/kg (LNP dose, approx.)",
            f"% survival at 48h - {arm}", val, "n=10", note,
        )

    # --- Figure 6E: 48h survival, LNP470 vs LNP496, +/- gRNA (text gives
    # an exact 0% and a range 20-30%; midpoint used for the ranged values).
    GALLERIA_6E = [
        (formulation_ids["L496"], _CARGO_CAS13A, "496 LNP-Cas13a (no gRNA)", 0,
         "Figure 6E; text-exact ('0% for LNP-Cas13a')."),
        (formulation_ids["L496"], _CARGO_CAS13A_GRNA, "496 LNP-Cas13a-gRNA", 25,
         "Figure 6E; text gives a range ('20-30% for LNP-Cas13a-gRNA'), midpoint used."),
        (formulation_ids["L470"], _CARGO_CAS13A_GRNA, "470 LNP-Cas13a-gRNA", 25,
         "Figure 6E; text gives a range ('20-30% for LNP-Cas13a-gRNA'), midpoint used."),
    ]
    for fid, cargo, arm, val, note in GALLERIA_6E:
        n += _insert_experiment(
            conn, dataset_id, pub_id, fid, cargo, "16S rRNA (non-specific RNase)",
            "Galleria mellonella (E. fergusonii isolate no. 23 infection)", "whole organism", IV,
            1, "mg/kg (LNP dose, approx.)",
            "% survival at 48h (Fig 6E cohort)", val, "n=10", arm + " -- " + note,
        )

    # --- Figure 6F: mouse survival, 80h, LNP496 +/- gRNA (text-exact).
    MOUSE_80H = [
        (_CARGO_CAS13A, "496 LNP-Cas13a (no gRNA)", 10,
         "Figure 6F; text-exact ('survival rates of 10% or 70% for LNP496-Cas13a or "
         "LNP496-Cas13a-gRNA, respectively')."),
        (_CARGO_CAS13A_GRNA, "496 LNP-Cas13a-gRNA", 70,
         "Figure 6F; text-exact (see above)."),
    ]
    for cargo, arm, val, note in MOUSE_80H:
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids["L496"], cargo, "16S rRNA (non-specific RNase)",
            "mouse (E. fergusonii isolate no. 23 infection)", "whole organism", IV,
            1, "mg/kg (LNP dose, approx.)",
            "% survival at 80h", val, "n=10", arm + " -- " + note,
        )

    return n


# =======================================================================
# DATA: sgRNA / primer sequences (supplementary Word doc, Table 1)
# =======================================================================
SGRNA_SEQUENCES = [
    dict(
        sgrna_id="crRNA-16s_Kim2024",
        target_sequence="ACTTTACTCCCTTCCTCCCCGCTGAAAG",
        pam=None,
        target_gene="16S rRNA (universal bacterial target, used against E. coli/E. fergusonii)",
    ),
]

# The two "crRNA-16s-as/-s" rows are actually a complementary CLONING
# OLIGO PAIR (BsmBI-style overhangs: as='tatcc...', s='aaac...') used to
# build the gRNA-expression plasmid pKLC21::16s by Golden-Gate-style
# annealed-oligo cloning, not a synthesized crRNA product - stored here
# as primers, matching the paper's own "Primers" table heading. The
# SGRNA_SEQUENCES row above is the derived 16S-targeting spacer (the "s"
# oligo's sense strand with the "aaac" cloning overhang trimmed off).
PCR_PRIMERS = [
    dict(primer_name="crRNA-16s-as_Kim2024",
         forward_primer="tatccCTTTCAGCGGGGAGGAAGGGAGTAAAGT", reverse_primer=None,
         purpose="Cloning oligo (antisense) for annealed-oligo assembly of the pKLC21::16s "
                 "gRNA-expression plasmid; BsmBI-style 'tatcc' overhang."),
    dict(primer_name="crRNA-16s-s_Kim2024",
         forward_primer="aaacACTTTACTCCCTTCCTCCCCGCTGAAAGg", reverse_primer=None,
         purpose="Cloning oligo (sense) for annealed-oligo assembly of the pKLC21::16s "
                 "gRNA-expression plasmid; BsmBI-style 'aaac' overhang. Sense strand (overhang "
                 "trimmed) is also stored as the 16S-targeting spacer in sgrna_sequences."),
    dict(primer_name="Cas13a_spacer_detection_Kim2024",
         forward_primer="GATACGTTATAAGAATGAGATGGGAG", reverse_primer="AGGCTCTAGTTAGCCTAATCG",
         purpose="PCR confirmation of successful gRNA-spacer cloning into the Cas13a "
                 "(pKLC21) expression plasmid."),
]


def load_sgrna(conn, dataset_id, pub_id):
    for sg in SGRNA_SEQUENCES:
        conn.execute(
            """INSERT INTO sgrna_sequences
                   (sgrna_id, target_sequence, pam, target_gene, publication_id, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?)
               ON CONFLICT(sgrna_id) DO UPDATE SET
                   target_sequence=excluded.target_sequence, target_gene=excluded.target_gene""",
            (sg["sgrna_id"], sg["target_sequence"], sg["pam"], sg["target_gene"], pub_id, dataset_id),
        )


def load_primers(conn, dataset_id, pub_id):
    n = 0
    for p in PCR_PRIMERS:
        exists = conn.execute(
            "SELECT 1 FROM pcr_primers WHERE primer_name = ?", (p["primer_name"],)
        ).fetchone()
        if exists:
            continue
        conn.execute(
            """INSERT INTO pcr_primers
                   (primer_name, forward_primer, reverse_primer, purpose, publication_id, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?)""",
            (p["primer_name"], p["forward_primer"], p["reverse_primer"], p["purpose"], pub_id, dataset_id),
        )
        n += 1
    return n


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

        dataset_id = update_source_dataset(conn)
        pub_id = get_or_create_publication(conn)
        print(f"  source_dataset = {dataset_id!r} (existing row updated), publication_id = {pub_id}")

        lipid_ids = load_lipids(conn, dataset_id)

        formulation_ids = load_formulations(conn, dataset_id, pub_id, lipid_ids)

        n_phys = load_physicochemical_measurements(conn, dataset_id, formulation_ids)
        print(f"  {n_phys} physicochemical_measurements rows inserted.")

        load_sgrna(conn, dataset_id, pub_id)
        print(f"  {len(SGRNA_SEQUENCES)} sgrna_sequences ensured.")

        n_primers = load_primers(conn, dataset_id, pub_id)
        print(f"  {n_primers} pcr_primers rows inserted.")

        n_exp = load_experiments(conn, dataset_id, pub_id, formulation_ids)
        print(f"  {n_exp} experiments rows inserted.")

        conn.commit()
        print("Done.")
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()


if __name__ == "__main__":
    sys.exit(main())