#!/usr/bin/env python3
"""
load_walther_2024.py
======================

Loads data from:

    Walther, J., Porenta, D., Wilbie, D., Seinen, C., Benne, N., Yang, Q.,
    de Jong, O.G., Lei, Z., Mastrobattista, E.
    "Comparative analysis of lipid Nanoparticle-Mediated delivery of
    CRISPR-Cas9 RNP versus mRNA/sgRNA for gene editing in vitro and
    in vivo."
    European Journal of Pharmaceutics and Biopharmaceutics 196 (2024) 114207.
    https://doi.org/10.1016/j.ejpb.2024.114207

into the same unified LNP sqlite database as load_bend_lnp_2025.py.

THE AUTHORS' OWN DATA-AVAILABILITY STATEMENT: "Data will be made
available on request." You said you've already emailed them for the
underlying raw data (per-mouse values, gel densitometry, flow cytometry
files, etc.) - this script does NOT wait for that. It loads only what
is already unambiguous, numeric, and printed in the paper + its
Supplementary Word document (mmc1.docx), which turned out to be more
than the BEND paper had: several of this paper's key results are stated
as exact percentages/fold-changes in running text and figure captions,
not just shown as bar-chart pixels.

WHAT THIS SCRIPT LOADS
-----------------------
  1. source_datasets / publications - one row each.
  2. lipids - this paper reuses C12-200, DOPE, cholesterol, and DOTAP
     (all already defined the same way in load_bend_lnp_2025.py) plus
     PEG-DMG (same lipid as "DMG-PEG2000" in that script, just written
     the other way round). The script looks each of these up by name
     FIRST (across the whole database, any dataset) and only creates a
     new row if genuinely not found - see `find_existing_lipid()`.
  3. formulations - 4 rows: pLNP-HDR / mLNP-HDR (the in vitro
     characterization formulations, WITH an ssDNA HDR template) and
     pLNP / mLNP (the in vivo formulations - same lipid mix, but
     without the HDR template per the paper's own Results section 3.3:
     "both formulations without HDR template"). Molar ratio
     C12-200:DOPE:cholesterol:PEG-DMG:DOTAP = 35:16:46.5:2.5:0.25
     (Methods 2.2); mass ratios (ionizable/phospholipid/cholesterol/peg,
     in µg) come from Supplementary Table 4, and were cross-checked:
     summing all 5 lipid masses and dividing by the sgRNA mass in that
     same table reproduces the paper's stated 40:1 total-lipid:sgRNA
     weight ratio to within rounding.
  4. physicochemical_measurements - size/PDI/zeta-potential for
     pLNP-HDR and mLNP-HDR, read directly from the table in Fig. 1A.
     (The in vivo pLNP/mLNP, without HDR template, don't get their own
     published size/PDI/zeta table in these files, so no row is created
     for them - see the caveats section below.)
  5. sgrna_sequences - the 4 sgRNA spacer sequences from Supplementary
     Table 1 (sgGFP, sgSTOP, sgTOM, and the Cy5.5-labeled sgTOM used
     for biodistribution).
  6. experiments - every place the paper gives an EXACT quoted number
     (not just a bar-chart position), namely:
       - in vitro gene knock-out / gene correction % at 30 nM sgRNA on
         the eGFP HEK293T reporter line, both formulations (Results
         3.2, explicit numbers in running text: "80% gene knock-out and
         15% gene correction ... versus 24% knock-out and 5% gene
         correction via pLNP").
       - in vitro cytokine induction, given as fold-change vs mature
         dendritic cells at 30 nM sgRNA (Results, discussing Fig. 2F:
         13-fold IFN-alpha for mLNP-HDR; 5-fold IFN-alpha, 3-fold
         TRAF6, 5-fold TNF-alpha for pLNP-HDR).
       - in vivo biodistribution, both at the whole-organ level and the
         liver-cell-subset level, given as exact percentages in the
         Fig. 3 caption text.
       - in vivo gene knock-out: "60% tdTomato-positive hepatocytes"
         for mLNP (Results 3.3 / Fig. 3F caption); tdTomato was not
         detected in LSEC/myeloid/Kupffer/dendritic cells for mLNP, and
         no mouse treated with pLNP survived to be analyzed for editing
         (see caveats).

WHAT THIS SCRIPT DELIBERATELY DOES **NOT** LOAD
-------------------------------------------------
* The full sgRNA-concentration titration curves behind Fig. 2A/2B (only
  the single 30 nM point is given as text; the rest is bar-chart/heatmap
  pixels I'm not going to guess numbers from).
* Gel densitometry (trypsin/RNase protection %, Fig. 1D/E) - the text
  only gives qualitative statements plus two round numbers ("~20%
  degradation... up to 50% with 50% trypsin") that aren't clearly tied
  to one specific condition/formulation; too ambiguous to attach to a
  clean row.
* Per-mouse biodistribution values (Fig. 3C) - only means are shown, no
  table; the percentages in item 7 above are organ/cell-subset-level
  aggregates the authors themselves state as text, which is different
  from reading individual data points off a scatter plot.
* Antibody panel / flow-cytometry gating tables (Supp. Tables 2-3) -
  these are flow cytometry methodology, not LNP formulation or efficacy
  data, so out of scope for this schema.
* CAUTION FLAG: all mice dosed with pLNP (RNP + sgRNA, no HDR, at
  RNP = 15 uM) died within 20 h of IV injection in the in vivo study
  (Results 3.3) - suspected LPS/endotoxin contamination of the in-house
  Cas9 protein prep, NOT necessarily an inherent property of the
  formulation (see Discussion). This is recorded in the pLNP
  formulation's `notes` field so it isn't lost, but it means there is
  NO in vivo gene-editing efficacy data for pLNP at all (only the 4-hour
  biodistribution timepoint, taken before the animals would have been
  affected).
* The 2 HDR donor (ssDNA) sequences from Supplementary Table 1 - there's
  no dedicated table for these. They're recorded only as a length/purpose
  note on the two -HDR formulations' `notes` field, the same way you'd
  note any other un-tabled methodological detail. An earlier draft of
  this script added a bolt-on `hdr_templates` table (mirroring
  `sgrna_sequences`/`pcr_primers`) to hold the actual sequences, but with
  only 2 rows from a single paper and no plan to use donor-sequence
  design as a model feature, it wasn't worth the schema footprint - easy
  to reintroduce later if HDR-repair-outcome modeling becomes an actual
  thread in the thesis.

Usage
-----
    python3 load_walther_2024.py                       # default DB path
    python3 load_walther_2024.py --db /path/to/lnp.db  # override path

Idempotent: safe to re-run. Lipids are deduplicated the same way as in
load_bend_lnp_2025.py (global lookup by canonical_smiles first, since
your schema's UNIQUE constraint is table-wide, not per-dataset).
"""

import argparse
import sqlite3
import sys
from pathlib import Path

DEFAULT_DB_PATH = "/home/em3g20/lnp/lnp.db"


# =======================================================================
# Optional: name -> SMILES via OPSIN, and RDKit canonicalization/MW.
# Only needed here to (re)generate C12-200's structure if it isn't
# already in the database from load_bend_lnp_2025.py. Same code as that
# script, duplicated so this file is self-contained.
# =======================================================================
try:
    from py2opsin import py2opsin

    def name_to_smiles(name):
        if not name:
            return None
        try:
            return py2opsin(name, output_format="SMILES") or None
        except Exception:
            return None

    OPSIN_AVAILABLE = True
except ImportError:
    def name_to_smiles(name):
        return None

    OPSIN_AVAILABLE = False

try:
    from rdkit import Chem

    def canonicalize(smiles):
        if not smiles:
            return None
        mol = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(mol) if mol else None

    RDKIT_AVAILABLE = True
except ImportError:
    def canonicalize(smiles):
        return smiles

    RDKIT_AVAILABLE = False


def hydroxy_yl(tail_ol):
    if not tail_ol.endswith("an-2-ol"):
        raise ValueError(f"unexpected tail alcohol name: {tail_ol!r}")
    base = tail_ol[: -len("an-2-ol")]
    sep = "-" if base[0].isdigit() else ""
    return f"2-hydroxy{sep}{base}yl"


def build_200_name(tail_ol):
    """Validated in load_bend_lnp_2025.py against the BEND paper's own
    reported LC-MS masses (matched to within 0.05 Da). Used here only to
    regenerate C12-200 (the linear-lipid control from that same paper,
    reused as the ionizable lipid in this one) if it isn't already in
    the database."""
    tail_yl = hydroxy_yl(tail_ol)
    n_c = f"bis({tail_yl})amino"
    pip_sub = f"4-(2-({n_c})ethyl)piperazin-1-yl"
    n_b = f"(2-({pip_sub})ethyl)({tail_yl})amino"
    subst_a = f"2-({n_b})ethyl"
    return f"1,1'-(({subst_a})azanediyl)bis({tail_ol})"


# No schema additions needed - everything from your original schema is
# assumed to already exist (this script targets the same database as
# load_bend_lnp_2025.py), and the HDR donor sequences are recorded as a
# formulation-level note rather than a dedicated table (see WHAT THIS
# SCRIPT DELIBERATELY DOES NOT LOAD, above).


# =======================================================================
# DATA
# =======================================================================

SOURCE_DATASET = {
    "dataset_id": "walther_2024_rnp_vs_mrna",
    "dataset_name": "LNP-delivered Cas9 RNP vs mRNA/sgRNA for gene editing (Walther et al. 2024, EJPB)",
    "source_url": "https://doi.org/10.1016/j.ejpb.2024.114207",
    "local_path": "1s2.0S093964112400033Xmain.pdf; 1s2.0S093964112400033Xmmc1.docx",
    "file_format": "pdf+docx",
    "description": (
        "Head-to-head comparison of LNPs delivering CRISPR-Cas9 as a "
        "ribonucleoprotein (RNP, 'pLNP') vs as mRNA+sgRNA ('mLNP'), both "
        "with and without a co-formulated ssDNA HDR template, using a "
        "C12-200/DOPE/cholesterol/PEG-DMG/DOTAP lipid mix. In vitro on "
        "eGFP/HDR-Stoplight HEK293T and eGFP HEPA1-6 reporter lines; "
        "in vivo biodistribution and gene knock-out in Ai9 tdTomato mice. "
        "Authors' data-availability statement: 'Data will be made "
        "available on request' - this load covers only numbers already "
        "printed as text/tables in the article + its Supplementary Word "
        "document, not the raw underlying data."
    ),
    "n_records": 4,
}

PUBLICATION = {
    "doi": "10.1016/j.ejpb.2024.114207",
    "pmid": None,
    "title": (
        "Comparative analysis of lipid Nanoparticle-Mediated delivery of "
        "CRISPR-Cas9 RNP versus mRNA/sgRNA for gene editing in vitro and "
        "in vivo"
    ),
    "journal": "European Journal of Pharmaceutics and Biopharmaceutics",
    "year": 2024,
    "authors": (
        "Walther J, Porenta D, Wilbie D, Seinen C, Benne N, Yang Q, "
        "de Jong OG, Lei Z, Mastrobattista E"
    ),
    "url": "https://doi.org/10.1016/j.ejpb.2024.114207",
}

# candidate common_names to search for (in case an earlier load used a
# slightly different spelling), and a fallback definition to insert if
# genuinely not found anywhere in the database yet.
LIPID_SPECS = {
    "C12-200": dict(
        aliases=["C12-200"],
        lipid_class="ionizable",
        lipid_code="C12-200",
        smiles_fn=lambda: name_to_smiles(build_200_name("dodecan-2-ol")) if OPSIN_AVAILABLE else None,
        molecular_weight=1136.96,  # matches load_bend_lnp_2025.py's C12-200 exactly
    ),
    "DOPE": dict(
        aliases=["DOPE"],
        lipid_class="helper",
        lipid_code="4004-05-1",
        smiles_fn=lambda: "CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC",
        molecular_weight=744.03,
    ),
    "Cholesterol": dict(
        aliases=["Cholesterol", "CHOL"],
        lipid_class="sterol",
        lipid_code="57-88-5",
        smiles_fn=lambda: "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
        molecular_weight=386.65,
    ),
    "DOTAP": dict(
        aliases=["DOTAP"],
        lipid_class="cationic",
        lipid_code="132172-61-3",
        smiles_fn=lambda: "CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)[N+](C)(C)C",
        molecular_weight=698.55,
    ),
    "PEG-DMG": dict(
        # same lipid as "DMG-PEG2000" in load_bend_lnp_2025.py, just
        # written the other way round (1,2-dimyristoyl-rac-glycero-3-
        # methoxypolyethyleneglycol-2000, Methods 2.2). PEG chain length
        # is variable/lot-dependent, so no single SMILES is stored here
        # either - see that script's docstring for the same reasoning.
        aliases=["DMG-PEG2000", "PEG-DMG", "DMG-PEG"],
        lipid_class="peg",
        lipid_code=None,
        smiles_fn=lambda: None,
        molecular_weight=2509.2,
    ),
}

# --- sgRNA / HDR sequences: Supplementary Table 1 (mmc1.docx) ----------
SGRNA_SEQUENCES = [
    dict(sgrna_id="sgGFP_Walther2024", target_sequence="GCUGAAGCACUGCACGCCGU",
         pam=None, target_gene="eGFP (reporter cell knock-in construct)"),
    dict(sgrna_id="sgSTOP_Walther2024", target_sequence="GCUUACUUGUACAGCCGUCC",
         pam=None, target_gene="HEK293T HDR Stoplight reporter (mCherry-STOP-eGFP)"),
    dict(sgrna_id="sgTOM_Walther2024", target_sequence="AAGUAAAACCUCUACAAAUG",
         pam=None, target_gene="Ai9 tdTomato reporter locus (mouse, B6.Cg-Gt(ROSA)26Sortm9(CAG-tdTomato)Hze/J)"),
    dict(sgrna_id="Cy5.5-sgTOM_Walther2024", target_sequence="[Cyanin5.5]AAGUAAAACCUCUACAAAUG",
         pam=None, target_gene="Ai9 tdTomato reporter locus (mouse) - Cy5.5-labeled variant used for biodistribution"),
]

# HDR donor sequences (Supplementary Table 1) are not stored as rows -
# see docstring. Just the length/target summary, folded into the two
# -HDR formulations' `notes` field below (86 nt eGFP-reporter donor,
# 81 nt HEK293T-Stoplight donor; both PAM-silencing, edited nt lowercase
# in the source table).

# --- Formulations --------------------------------------------------------
# Molar ratio C12-200:DOPE:cholesterol:PEG-DMG:DOTAP = 35:16:46.5:2.5:0.25
# (Methods 2.2). Mass ratios (ug, per an 18 ul aqueous / 6 ul ethanol prep)
# from Supplementary Table 4 - this is a genuine mass-parts ratio, not
# normalized to anything else, matching the convention your schema's
# *_mass_ratio columns use elsewhere (e.g. Moderna/Pfizer-style
# "50:10:38.5:1.5"). Cross-check: (9.89+2.96+4.47+1.24+0.04)/0.46 = 40.4,
# matching the paper's stated 40:1 total-lipid:sgRNA weight ratio.
_MOLAR_RATIO = dict(ionizable_mol_pct=35, helper_mol_pct=16, sterol_mol_pct=46.5,
                     peg_mol_pct=2.5, fifth_component_mol_pct=0.25)
_MASS_RATIO = dict(ionizable_mass_ratio=9.89, phospholipid_mass_ratio=2.96,
                    cholesterol_mass_ratio=4.47, peg_mass_ratio=1.24)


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
               dataset_name=excluded.dataset_name, source_url=excluded.source_url,
               local_path=excluded.local_path, file_format=excluded.file_format,
               description=excluded.description, n_records=excluded.n_records""",
        SOURCE_DATASET,
    )
    return SOURCE_DATASET["dataset_id"]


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
    """Look up a lipid by any of its known common_name spellings,
    anywhere in the database (not scoped to this dataset) - lipids are
    deduplicated entities per your schema's own design principle."""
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
    """Returns (lipid_id, created) - created=False whenever an existing row
    was reused, whether that reuse was found by canonical_smiles up front
    or only discovered via the UNIQUE-constraint fallback (which is exactly
    what happens when a prior dataset stored this same lipid under a name
    spelling not in LIPID_SPECS' aliases list - see load_lipids)."""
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


def load_lipids(conn, dataset_id):
    ids = {}
    n_reused, n_created = 0, 0
    for key, spec in LIPID_SPECS.items():
        existing = find_existing_lipid(conn, spec["aliases"])
        if existing:
            ids[key] = existing
            n_reused += 1
            continue
        smiles = spec["smiles_fn"]()
        lipid_id, created = get_or_create_lipid_by_canonical(
            conn, dataset_id, common_name=key, lipid_class=spec["lipid_class"],
            lipid_code=spec["lipid_code"], smiles=smiles,
            molecular_weight=spec["molecular_weight"],
        )
        ids[key] = lipid_id
        if created:
            n_created += 1
        else:
            n_reused += 1
    print(f"  lipids: {n_reused} reused from existing database rows, {n_created} newly created.")
    return ids


def create_formulation(conn, dataset_id, pub_id, lipid_ids, formulation_id,
                        cargo_note, wt_ratio_note, extra_notes=""):
    notes = f"{cargo_note} {wt_ratio_note} {extra_notes}".strip()
    conn.execute(
        """INSERT OR IGNORE INTO formulations
               (formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                fifth_component_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                fifth_component_mol_pct,
                ionizable_mass_ratio, phospholipid_mass_ratio, cholesterol_mass_ratio,
                peg_mass_ratio,
                mixing_method, aqueous_buffer, dialysis_buffer, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (
            formulation_id, dataset_id, pub_id,
            lipid_ids["C12-200"], lipid_ids["DOPE"], lipid_ids["PEG-DMG"],
            lipid_ids["Cholesterol"], lipid_ids["DOTAP"],
            *[_MOLAR_RATIO[k] for k in (
                "ionizable_mol_pct", "helper_mol_pct", "sterol_mol_pct",
                "peg_mol_pct", "fifth_component_mol_pct")],
            *[_MASS_RATIO[k] for k in (
                "ionizable_mass_ratio", "phospholipid_mass_ratio",
                "cholesterol_mass_ratio", "peg_mass_ratio")],
            "pipette-mixing (bulk, 3:1 aqueous:ethanol volume ratio)",
            "nuclease-free water",
            "1X PBS (overnight dialysis, 300 kDa MWCO Float-A-Lyzer)",
            notes,
        ),
    )


def load_formulations(conn, dataset_id, pub_id, lipid_ids):
    create_formulation(
        conn, dataset_id, pub_id, lipid_ids, "Walther2024_pLNP-HDR",
        cargo_note="Cargo: Cas9 RNP (SpCas9 protein + sgRNA, 1:1 molar) + ssDNA HDR template (2:1 molar RNP:HDR).",
        wt_ratio_note="Total-lipid:sgRNA weight ratio 40:1 (Supp. Table 4).",
        extra_notes=(
            "Used for in vitro characterization (Fig. 1A) and in vitro gene "
            "editing assays (Fig. 2), targeting the eGFP HEK293T reporter "
            "(86 nt PAM-silencing ssDNA donor) or the HEK293T HDR-Stoplight "
            "reporter (81 nt PAM-silencing ssDNA donor); donor sequences "
            "in Supp. Table 1, not stored in this DB."
        ),
    )
    create_formulation(
        conn, dataset_id, pub_id, lipid_ids, "Walther2024_mLNP-HDR",
        cargo_note="Cargo: Cas9 mRNA + sgRNA (4:1 wt mRNA:sgRNA) + ssDNA HDR template.",
        wt_ratio_note="Total-lipid:sgRNA weight ratio 40:1, same lipid prep as pLNP-HDR (Supp. Table 4).",
        extra_notes=(
            "Used for in vitro characterization (Fig. 1A) and in vitro gene "
            "editing assays (Fig. 2), targeting the eGFP HEK293T reporter "
            "(86 nt PAM-silencing ssDNA donor) or the HEK293T HDR-Stoplight "
            "reporter (81 nt PAM-silencing ssDNA donor); donor sequences "
            "in Supp. Table 1, not stored in this DB."
        ),
    )
    create_formulation(
        conn, dataset_id, pub_id, lipid_ids, "Walther2024_pLNP",
        cargo_note="Cargo: Cas9 RNP + sgRNA, NO HDR template (Results 3.3: 'both formulations without HDR template').",
        wt_ratio_note="Same lipid composition/ratio as pLNP-HDR; RNP = 15 uM for the in vivo dose.",
        extra_notes=(
            "In vivo only (biodistribution + Ai9 knock-out study). CAUTION: "
            "all mice dosed with this formulation died within 20 h of IV "
            "injection, suspected due to LPS/endotoxin contamination of the "
            "in-house Cas9 protein prep rather than the LNP itself (Discussion) "
            "- no in vivo editing-efficacy data exists for this formulation, "
            "only the 4 h biodistribution timepoint."
        ),
    )
    create_formulation(
        conn, dataset_id, pub_id, lipid_ids, "Walther2024_mLNP",
        cargo_note="Cargo: Cas9 mRNA + sgRNA, NO HDR template (Results 3.3).",
        wt_ratio_note="Same lipid composition/ratio as mLNP-HDR.",
        extra_notes="In vivo only (biodistribution + Ai9 knock-out study, dose 0.1 mg/kg... see Methods 2.12).",
    )


def load_physicochemical_measurements(conn, dataset_id):
    # Fig. 1A table - the only formulations with a published size/PDI/zeta
    # table in these files (see module docstring: the no-HDR in vivo
    # pLNP/mLNP don't have their own baseline characterization table here).
    rows = [
        ("Walther2024_pLNP-HDR", 245, 0.26, -10.8, "Fig. 1A"),
        ("Walther2024_mLNP-HDR", 150, 0.12, -12.4, "Fig. 1A"),
    ]
    n = 0
    for formulation_id, size, pdi, zeta, label in rows:
        exists = conn.execute(
            "SELECT 1 FROM physicochemical_measurements WHERE formulation_id = ? AND batch_or_replicate_label = ?",
            (formulation_id, label),
        ).fetchone()
        if exists:
            continue
        conn.execute(
            """INSERT INTO physicochemical_measurements
                   (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                    is_synthetic, batch_or_replicate_label)
               VALUES (?, ?, ?, ?, ?, 0, ?)""",
            (formulation_id, dataset_id, size, pdi, zeta, label),
        )
        n += 1
    return n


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


# --- experiments: every number the paper states explicitly as text -----
# (formulation_id, cargo_type, target_gene, model_type, delivery_target,
#  route, dose, dose_unit, value_name, value, replicate_label, notes)
EXPERIMENT_ROWS = [
    # In vitro gene editing at 30 nM sgRNA, eGFP HEK293T reporter (Results 3.2)
    ("Walther2024_pLNP-HDR", "Cas9 RNP + HDR", "eGFP", "eGFP HEK293T reporter", "in vitro",
     None, 30, "nM sgRNA", "gene knock-out (%)", 24, "n=3",
     "Results 3.2, main text (explicit number, not read off Fig. 2A)."),
    ("Walther2024_pLNP-HDR", "Cas9 RNP + HDR", "eGFP", "eGFP HEK293T reporter", "in vitro",
     None, 30, "nM sgRNA", "gene correction / HDR (%)", 5, "n=3",
     "Results 3.2, main text."),
    ("Walther2024_mLNP-HDR", "Cas9 mRNA + sgRNA + HDR", "eGFP", "eGFP HEK293T reporter", "in vitro",
     None, 30, "nM sgRNA", "gene knock-out (%)", 80, "n=3",
     "Results 3.2, main text: 'about a 5-fold higher efficiency compared to pLNP'."),
    ("Walther2024_mLNP-HDR", "Cas9 mRNA + sgRNA + HDR", "eGFP", "eGFP HEK293T reporter", "in vitro",
     None, 30, "nM sgRNA", "gene correction / HDR (%)", 15, "n=3",
     "Results 3.2, main text."),
    # In vitro cytokine induction, fold vs mature DC, 30 nM sgRNA (Results, Fig. 2F)
    ("Walther2024_mLNP-HDR", "Cas9 mRNA + sgRNA + HDR", "IFNA1", "bone-marrow-derived dendritic cells", "in vitro",
     None, 30, "nM sgRNA", "relative expression vs mature DC (fold, qPCR)", 13, None,
     "Results text discussing Fig. 2F."),
    ("Walther2024_pLNP-HDR", "Cas9 RNP + HDR", "IFNA1", "bone-marrow-derived dendritic cells", "in vitro",
     None, 30, "nM sgRNA", "relative expression vs mature DC (fold, qPCR)", 5, None,
     "Results text discussing Fig. 2F."),
    ("Walther2024_pLNP-HDR", "Cas9 RNP + HDR", "TRAF6", "bone-marrow-derived dendritic cells", "in vitro",
     None, 30, "nM sgRNA", "relative expression vs mature DC (fold, qPCR)", 3, None,
     "Results text discussing Fig. 2F."),
    ("Walther2024_pLNP-HDR", "Cas9 RNP + HDR", "TNF", "bone-marrow-derived dendritic cells", "in vitro",
     None, 30, "nM sgRNA", "relative expression vs mature DC (fold, qPCR)", 5, None,
     "Results text discussing Fig. 2F."),
    # In vivo biodistribution, whole-organ level, 4 h post IV (Fig. 3D caption)
    ("Walther2024_pLNP", "Cas9 RNP + Cy5.5-sgTOM", None, "Ai9 mouse", "liver",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM signal (relative organ distribution)", 42, "n=4",
     "Fig. 3D caption."),
    ("Walther2024_pLNP", "Cas9 RNP + Cy5.5-sgTOM", None, "Ai9 mouse", "lungs",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM signal (relative organ distribution)", 46, "n=4",
     "Fig. 3D caption."),
    ("Walther2024_pLNP", "Cas9 RNP + Cy5.5-sgTOM", None, "Ai9 mouse", "spleen",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM signal (relative organ distribution)", 11, "n=4",
     "Fig. 3D caption."),
    ("Walther2024_mLNP", "Cas9 mRNA + Cy5.5-sgTOM", None, "Ai9 mouse", "liver",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM signal (relative organ distribution)", 35, "n=3",
     "Fig. 3D caption (n=3: one mLNP injection was not successful)."),
    ("Walther2024_mLNP", "Cas9 mRNA + Cy5.5-sgTOM", None, "Ai9 mouse", "kidneys",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM signal (relative organ distribution)", 33, "n=3",
     "Fig. 3D caption."),
    ("Walther2024_mLNP", "Cas9 mRNA + Cy5.5-sgTOM", None, "Ai9 mouse", "lungs",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM signal (relative organ distribution)", 32, "n=3",
     "Fig. 3D caption."),
    # In vivo biodistribution, liver cell-subset level (Fig. 3E caption)
    ("Walther2024_pLNP", "Cas9 RNP + Cy5.5-sgTOM", None, "Ai9 mouse", "liver_hepatocytes",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM+ cells (liver cell subset)", 12, "n=4",
     "Fig. 3E caption."),
    ("Walther2024_pLNP", "Cas9 RNP + Cy5.5-sgTOM", None, "Ai9 mouse", "liver_LSEC",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM+ cells (liver cell subset)", 71, "n=4",
     "Fig. 3E caption."),
    ("Walther2024_pLNP", "Cas9 RNP + Cy5.5-sgTOM", None, "Ai9 mouse", "liver_myeloid",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM+ cells (liver cell subset)", 0.11, "n=4",
     "Fig. 3E caption."),
    ("Walther2024_pLNP", "Cas9 RNP + Cy5.5-sgTOM", None, "Ai9 mouse", "liver_dendritic",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM+ cells (liver cell subset)", 14, "n=4",
     "Fig. 3E caption."),
    ("Walther2024_pLNP", "Cas9 RNP + Cy5.5-sgTOM", None, "Ai9 mouse", "liver_APC",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM+ cells (liver cell subset)", 2.66, "n=4",
     "Fig. 3E caption."),
    ("Walther2024_mLNP", "Cas9 mRNA + Cy5.5-sgTOM", None, "Ai9 mouse", "liver_hepatocytes",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM+ cells (liver cell subset)", 41, "n=3",
     "Fig. 3E caption."),
    ("Walther2024_mLNP", "Cas9 mRNA + Cy5.5-sgTOM", None, "Ai9 mouse", "liver_LSEC",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM+ cells (liver cell subset)", 46, "n=3",
     "Fig. 3E caption."),
    ("Walther2024_mLNP", "Cas9 mRNA + Cy5.5-sgTOM", None, "Ai9 mouse", "liver_dendritic",
     "IV (tail vein)", 20, "ug sgRNA (total)", "%Cy5.5-sgTOM+ cells (liver cell subset)", 13, "n=3",
     "Fig. 3E caption."),
    # In vivo gene knock-out, 7 days post IV, Ai9 tdTomato (Results 3.3 / Fig. 3F)
    ("Walther2024_mLNP", "Cas9 mRNA + sgTOM", "tdTomato (Ai9 cassette)", "Ai9 mouse", "liver_hepatocytes",
     "IV (tail vein)", None, None, "%tdTomato+ cells (gene knock-out)", 60, "n=4",
     "Results 3.3 main text + Fig. 3F caption. Not detected (0%, below "
     "reporting threshold) in LSEC, myeloid cells, Kupffer cells, or "
     "dendritic cells for this same formulation - not separately rowed "
     "here since the paper doesn't give exact sub-1% figures for those."),
]


def load_experiments(conn, dataset_id, pub_id):
    n = 0
    for (formulation_id, cargo_type, target_gene, model_type, delivery_target,
         route, dose, dose_unit, value_name, value, replicate_label, notes) in EXPERIMENT_ROWS:
        exists = conn.execute(
            "SELECT 1 FROM experiments WHERE formulation_id = ? AND value_name = ? AND delivery_target = ?",
            (formulation_id, value_name, delivery_target),
        ).fetchone()
        if exists:
            continue
        conn.execute(
            """INSERT INTO experiments
                   (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                    model_type, delivery_target, route_of_administration, dose, dose_unit,
                    value_name, value, replicate_label, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (formulation_id, dataset_id, pub_id, cargo_type, target_gene, model_type,
             delivery_target, route, dose, dose_unit, value_name, value, replicate_label, notes),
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

        dataset_id = get_or_create_source_dataset(conn)
        pub_id = get_or_create_publication(conn)
        print(f"  source_dataset = {dataset_id!r}, publication_id = {pub_id}")

        lipid_ids = load_lipids(conn, dataset_id)

        load_formulations(conn, dataset_id, pub_id, lipid_ids)
        print("  4 formulations ensured (pLNP-HDR, mLNP-HDR, pLNP, mLNP).")

        n_phys = load_physicochemical_measurements(conn, dataset_id)
        print(f"  {n_phys} physicochemical_measurements rows inserted (pLNP-HDR/mLNP-HDR only).")

        load_sgrna(conn, dataset_id, pub_id)
        print(f"  {len(SGRNA_SEQUENCES)} sgrna_sequences ensured.")

        n_exp = load_experiments(conn, dataset_id, pub_id)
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