#!/usr/bin/env python3
"""
load_masarwy_2025.py
=====================

Loads data from:

    Masarwy, R., Breier, D., Stotsky-Oterin, L., Ad-El, N., Qassem, S.,
    Somu Naidu, G., Aitha, A., Ezra, A., Goldsmith, M., Hazan-Halevy, I.,
    Peer, D. "Targeted CRISPR/Cas9 Lipid Nanoparticles Elicits Therapeutic
    Genome Editing in Head and Neck Cancer." Advanced Science 2025, 12,
    2411032. https://doi.org/10.1002/advs.202411032

into the same unified LNP sqlite database as load_bend_lnp_2025.py,
load_walther_2024.py and load_onuma_2024.py.

CARGO: Cas9 mRNA (5-methoxyuridine modified) + sgRNA (highly modified),
co-encapsulated - i.e. this is an mRNA-cargo paper, NOT an RNP paper (no
protein is delivered; only nucleic acids). Its distinguishing feature is
antibody-mediated active targeting: the lead lipid's LNPs are conjugated
post-formation to an anti-EGFR (or isotype-control) antibody via the
ASSET (anchored secondary enabling targeting) linker system, for
intratumoral CRISPR knockout of SOX2 in head-and-neck cancer.

DATA SOURCE CAVEAT (unlike load_onuma_2024.py): this paper's Supporting
Information is a Word document of figure legends/lipid-synthesis text,
NOT a source-data spreadsheet - there is no mmc2.xlsx equivalent here.
Every quantitative value loaded below that isn't given as an exact
number in the main-text prose is instead read off the printed bar charts
(Figures 2C-F, 3A-B, 4B-E, 5C, 6H) the same way the BEND/Walther loaders
handled figures without source data. Each such row's `notes` field says
"chart-estimated" explicitly and cites the figure. Treat these as
approximate (+/- a few percent / a few nm), not exact.

WHAT THIS SCRIPT LOADS
-----------------------
  1. source_datasets / publications - one row each.
  2. lipids - 5 ionizable lipids from the paper's screening library:
       - Lipid 24, Lipid 30, Lipid 31: newly-designed for this paper,
         with FULL IUPAC-style names given verbatim in the supplementary
         Word document's synthesis section (e.g. Lipid 31 =
         "10-(8-((2-hexyldecanoyl)oxy)octyl)-2-methyl-6-oxo-7-oxa-2,5,10-
         triazaoctadecan-18-yl 2-hexyldecanoate"). All 3 resolved cleanly
         via OPSIN and cross-validated against the SI's own ESI-MS
         [M+1]+ values (calc. 921.53/809.31/908.49 vs reported
         922.2/810.1/909.2 - matches to within rounding for all three).
       - Lipid 14, Lipid 15: "synthesized and designed as previously
         described" (refs 27, 28 = Ramishetti et al., Adv Mater 2020,
         32, e1906128; Elia et al., ACS Nano 2021, 15, 9627) - structures
         ARE drawn in Figure 2B but no IUPAC name is given anywhere in
         this paper or its SI, so (same policy as CL4H6/CL4F6 in
         load_onuma_2024.py) these are stored name-only (empty smiles /
         NULL canonical_smiles) rather than transcribed by eye from a
         rendered 2D structure image, which risks a wrong connectivity
         that would silently corrupt the database. Resolve from the
         cited references directly if you want real structures for
         these two.
     Plus reused lookups for DSPC, Cholesterol, PEG-DMG (all expected
     already in the database from the BEND/Onuma loads).
  3. formulations - 7 rows, all at the same ionizable:DSPC:chol:PEG-DMG
     = 50:10:38:2 molar ratio (Methods "Preparation of LNPs" - see note
     in the code below about a numeric discrepancy with the Figure 2
     caption's "50:10:38:0.1", resolved in favor of the Methods number):
       - Masarwy2025_L14_cLNP / _L15_cLNP / _L24_cLNP / _L30_cLNP:
         screening-only, never carried past Figure 3.
       - Masarwy2025_L31_naked: the lead lipid, no antibody conjugated.
         Used both for its own screening data point (Figure 3B) and as
         the "naked cLNP" baseline in Figures 4-6.
       - Masarwy2025_L31_iso: L31-cLNPs coated with isotype-control
         antibody (Rat IgG2a, clone 2A3) via ASSET, ~1:1 ASSET:mAb wt
         ratio, ~100% bioconjugation efficiency (Methods) - non-targeting
         control, called "I-" prefix in the paper (I-sgSOX2, I-sgNC).
       - Masarwy2025_L31_EGFR: L31-cLNPs coated with anti-human EGFR mAb
         (clone ICR10) the same way - the active targeting arm, called
         "T-" prefix in the paper (T-sgSOX2, T-sgNC).
     NOT loaded as separate formulations: cargo-only variants (sgSOX2 vs
     sgYAP1 vs sgNC vs Fluc-mRNA vs GFP-mRNA are all the SAME physical
     lipid/antibody formulation with different RNA payloads swapped in -
     cargo identity is carried on the `experiments` rows instead, same
     convention as load_onuma_2024.py).
  4. physicochemical_measurements - 8 rows: one per lipid from the
     Figure 2C-F screening panel (L14/L15/L24/L30/L31, all "naked"/
     unconjugated) plus one per conjugation state from the Figure 4B-D
     re-characterization panel (naked/iso/EGFR-L31, post-ASSET). All
     chart-estimated (see caveat above) - size, PDI, zeta; encapsulation
     % only available for the screening panel (Figure 2F), not reported
     again in Figure 4.
  5. experiments - in vitro dose-selection viability (Figure 3A, 10 ug/mL
     endpoint), in vitro SOX2 gene-editing screening (Figure 3B) and
     naked/iso/EGFR comparison (Figure 4E, with the EGFR value taken
     from Figure 4F's exact indel-contribution breakdown rather than
     Figure 4E's own chart-read, since 4F gives an exact number for the
     same measurement - see code comments), in vivo cellular uptake
     (Figure 5C, %GFP+ of CD44+ tumor cells), in vivo SOX2 editing after
     IT injection (Figure 6B/C, text-stated), and in vivo tumor volume /
     survival at week 6 (Figure 6H/I, text-stated + chart-estimated).
  6. sgrna_sequences - the 4 guides given exact sequences in the Methods
     ("RNA Sequences" section): 3 SOX2 candidate guides (A/B/C - A was
     selected) and the YAP1 positive-control guide. NOT tied to a
     formulation_id (guide-selection screening in this paper used RNP
     transfection, not LNPs - see exclusions below); sequences are still
     worth having in the shared sgrna_sequences table.
  7. pcr_primers - the SOX2-locus genotyping primer pair(s) given in the
     Methods "Sanger Analysis of Gene Editing" section.

WHAT THIS SCRIPT DELIBERATELY DOES **NOT** LOAD
-------------------------------------------------
* Figure 1 / Figure S1-S3 (sgRNA-A/B/C screening, YAP1 positive-control
  editing, DAPI-Annexin viability): this is Cas9-PROTEIN RNP lipofection
  (no LNP formulation at all, used only to pick sgSOX2-A before any LNP
  work begins) - out of scope for an LNP-formulation database. The 4
  sgRNA sequences themselves are still loaded (see above).
* Figure 3A's full 1-10 ug/mL viability dose-response curve and Figure
  S4's dot-plot detail: only the 10 ug/mL endpoint (the concentration
  actually used for all downstream work) is loaded, same "skip the dense
  titration curve" policy as the other three loaders.
* Figure 5A/B (luciferase biodistribution imaging) and Figure S6-S7:
  described only qualitatively in the text ("EGFR-tLNPs achieved highest
  luciferase expression... minimal leakage to spleens/livers") with no
  numeric bar values given anywhere - nothing precise to transcribe.
* Figure 6E/F/S11 (weekly IVIS fluorescence imaging montages, 12-week
  follow-up) and Figure 6G (the full tumor-growth time-course, days
  0-84): dense repeated-measures imaging data, same "too granular for a
  single clean row" policy as PK/biodistribution time-courses excluded
  from the other loaders. The week-6 snapshot (Figure 6H) and the
  survival-at-week-6 numbers explicitly stated in the text ARE loaded.
* Figure 6I's full 15-week Kaplan-Meier curve for all 5 arms: only the
  two percentages given explicitly as text (T-sgSOX2 100%, I-sgNC 40%)
  are loaded; the I-sgSOX2/T-sgNC/UT curves are visually estimable but
  not stated as clean numbers anywhere, so left out rather than guessed.
* Figure S8/S9 (in vivo indel plots in tumor/liver/spleen - confirms no
  off-target editing from IT injection) and Figure S10 (liver enzyme /
  kidney / cytokine toxicity panel, 24-48h post-IV): the paper's
  headline finding ("no significant differences... not toxic or
  immunogenic") is preserved as a note on the EGFR/iso formulations
  instead of transcribing the full panel, same policy as the Onuma
  loader's serum-biochemistry exclusion.

Usage
-----
    python3 load_masarwy_2025.py                       # default DB path
    python3 load_masarwy_2025.py --db /path/to/lnp.db  # override path

Idempotent: safe to re-run. Lipids are deduplicated the same way as in
the other three loaders (global lookup by canonical_smiles first, plus a
name-alias lookup, since your schema's UNIQUE constraint is table-wide).
"""

import argparse
import sqlite3
import sys
from pathlib import Path

DEFAULT_DB_PATH = "/home/em3g20/lnp/lnp.db"


# =======================================================================
# Optional: name -> SMILES via OPSIN, and RDKit canonicalization/MW.
# Same code as the other three loaders, duplicated so this file is
# self-contained.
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
# DATA: source_dataset / publication
# =======================================================================

SOURCE_DATASET = {
    "dataset_id": "masarwy_2025_egfr_targeted_sox2_lnp",
    "dataset_name": (
        "EGFR-targeted CRISPR/Cas9 mRNA-LNP for SOX2 knockout in head "
        "and neck cancer (Masarwy et al. 2025, Advanced Science)"
    ),
    "source_url": "https://doi.org/10.1002/advs.202411032",
    "local_path": (
        "Advanced_Science__2025__Masarwy__...pdf (main); "
        "advs10439sup0001suppmat.docx (supplement - figure legends + "
        "lipid synthesis, no source-data spreadsheet)"
    ),
    "file_format": "pdf+docx",
    "description": (
        "Cas9 mRNA + sgRNA co-encapsulated LNPs (cLNPs) screened across "
        "5 proprietary ionizable lipids (L14, L15, L24, L30, L31) for "
        "knockout of SOX2 (a cancer-stem-cell transcription factor) in "
        "HNSCC cell lines. Lead lipid L31 was then post-formation "
        "conjugated to anti-EGFR (targeted, 'T-') or isotype-control "
        "('I-') antibodies via the ASSET linker system for intratumoral "
        "delivery in an HNSCC xenograft model. Anti-EGFR-targeted "
        "sgSOX2-cLNPs (T-sgSOX2) inhibited tumor growth by ~90% vs "
        "isotype-sgNC control and gave 100% survival to >84 days "
        "(vs 40% for isotype-control-treated mice), with no observed "
        "hepatotoxicity or immunogenicity. This paper has no source-data "
        "spreadsheet; values not stated as exact numbers in the text are "
        "chart-estimated from the printed bar graphs (see module "
        "docstring)."
    ),
    "n_records": 7,
}

PUBLICATION = {
    "doi": "10.1002/advs.202411032",
    "pmid": None,
    "title": (
        "Targeted CRISPR/Cas9 Lipid Nanoparticles Elicits Therapeutic "
        "Genome Editing in Head and Neck Cancer"
    ),
    "journal": "Advanced Science",
    "year": 2025,
    "authors": (
        "Masarwy R, Breier D, Stotsky-Oterin L, Ad-El N, Qassem S, "
        "Somu Naidu G, Aitha A, Ezra A, Goldsmith M, Hazan-Halevy I, Peer D"
    ),
    "url": "https://doi.org/10.1002/advs.202411032",
}


# =======================================================================
# DATA: lipids
# =======================================================================
# Full IUPAC-style names given verbatim in the supplementary Word
# document's "Lipid synthesis" section (compound names immediately
# preceding each final NMR/ESI-MS block for Lipid 24 / 30 / 31). Fed
# straight to OPSIN, not reconstructed from the Figure 2B structure
# drawings. MW cross-check against the SI's own ESI-MS [M+1]+ values:
#   L24: calc 921.53 vs reported 922.2 [M+1]+  (diff 0.3 - within rounding)
#   L30: calc 809.31 vs reported 810.1 [M+1]+  (diff 0.4)
#   L31: calc 908.49 vs reported 909.2 [M+1]+  (diff 0.3)
_NEW_LIPID_ROWS = [
    ("L24", "Lipid 24",
     "8-((2-((4-(Dimethylamino)butanoyl)oxy)ethyl)(8-(heptadecan-9-yloxy)-"
     "8-oxooctyl)amino)octyl 2-hexyldecanoate"),
    ("L30", "Lipid 30",
     "8-((2-((4-(Dimethylamino)butanoyl)oxy)ethyl)(6-oxo-6-(undecyloxy)"
     "hexyl)amino)octyl 2-hexyldecanoate"),
    ("L31", "Lipid 31",
     "10-(8-((2-hexyldecanoyl)oxy)octyl)-2-methyl-6-oxo-7-oxa-2,5,10-"
     "triazaoctadecan-18-yl 2-hexyldecanoate"),
]

# "Synthesized and designed as previously described" (refs 27, 28) -
# structures are drawn in Figure 2B but no IUPAC name is given anywhere
# in this paper or its SI. Left SMILES-unresolved rather than transcribed
# by eye from the structure drawing (same placeholder pattern as
# CL4H6/CL4F6 in load_onuma_2024.py / PEG lipids in the other loaders).
_PRIOR_LIPID_ROWS = [
    ("L14", "Lipid 14", "Ramishetti et al., Adv Mater 2020, 32, e1906128 (ref 27)"),
    ("L15", "Lipid 15", "Elia et al., ACS Nano 2021, 15, 9627 (ref 28)"),
]


def _make_lipid_specs():
    specs = {}
    for code, common_name, iupac_name in _NEW_LIPID_ROWS:
        smiles = name_to_smiles(iupac_name) if OPSIN_AVAILABLE else None
        specs[code] = dict(
            aliases=[common_name, code],
            common_name=common_name,
            lipid_class="ionizable",
            lipid_code=code,
            smiles=smiles,
            molecular_weight=mw_from_smiles(smiles),
        )
    for code, common_name, _ref in _PRIOR_LIPID_ROWS:
        specs[code] = dict(
            aliases=[common_name, code],
            common_name=common_name,
            lipid_class="ionizable",
            lipid_code=code,
            smiles=None,
            molecular_weight=None,
        )
    return specs


NEW_LIPID_SPECS = _make_lipid_specs()

# Reused/looked-up lipids (existing definitions preferred; these are the
# fallback if genuinely not found anywhere in the database yet). Same
# specs as load_onuma_2024.py's REUSED_LIPID_SPECS so that even a
# from-scratch create lands on the identical canonical_smiles.
REUSED_LIPID_SPECS = {
    "DSPC": dict(
        aliases=["DSPC"],
        common_name="DSPC", lipid_class="helper", lipid_code="816-94-4",
        smiles="CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC",
        molecular_weight=790.15,
    ),
    "Cholesterol": dict(
        aliases=["Cholesterol", "CHOL"],
        common_name="Cholesterol", lipid_class="sterol", lipid_code="57-88-5",
        smiles="CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
        molecular_weight=386.65,
    ),
    "PEG-DMG": dict(
        aliases=["DMG-PEG2000", "PEG-DMG", "DMG-PEG"],
        common_name="PEG-DMG", lipid_class="peg", lipid_code=None,
        smiles=None, molecular_weight=2509.2,
    ),
}


# =======================================================================
# DATA: formulation composition
# =======================================================================
# Methods, "Preparation of LNPs": "Cholesterol, DSPC, and PEG-DMG were
# purchased from Avanti Polar Lipids Inc. Briefly, one volume of lipid
# mixture (Ionizable lipid: DSPC: Chol: DMG-PEG at 50:10:38:2 molar
# ratio)... was mixed with three volumes of mCas9 (1 mg/mL)/sgRNA
# (2 mg/mL) (1:10 molar ratio RNA to ionizable lipid)... by the
# NanoAssemblr microfluidic mixing device."
#
# NOTE ON A DISCREPANCY IN THE SOURCE PAPER: the Figure 2 legend/body
# text (page 3-4, discussing Figure 2C-F) instead cites "50:10:38:0.1
# molar ratio [ref 8]" - which sums to 98.1 mol%, not 100. The Methods
# ratio (50:10:38:2) sums to exactly 100 and is Methods' own stated
# recipe for the LNPs actually characterized/used in this study, so it
# is used here as the authoritative value; the "0.1" in the body text
# looks like a transcription slip against the cited review (ref 8).
_MOLAR = dict(ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=38, peg_mol_pct=2)

_MIXING = "NanoAssemblr microfluidic mixing device (Precision NanoSystems)"
_AQUEOUS = (
    "mCas9 (1 mg/mL) / sgRNA (2 mg/mL) in citrate buffer pH 5.0; stated "
    "as '1:10 molar ratio RNA to ionizable lipid' (Methods) - not "
    "converted to the wt/charge-ratio columns below since it is an "
    "explicit molar ratio, not a charge (N:P) ratio; see this note "
    "instead of cationic_lipid_to_cargo_charge_ratio."
)
_DIALYSIS = "Dialyzed twice (Maxi GeBAflex tubes) against PBS pH 7.4 overnight to remove ethanol"

_TOXICITY_NOTE = (
    "No significant differences in liver enzymes (ALT/AST/ALP), kidney "
    "function parameters, or plasma cytokines (TNF-alpha/IL-10/IL-1beta) "
    "24-48h post-IV injection (1 mg/kg) vs PBS (Figure S10) - paper "
    "concludes not toxic/immunogenic at this dose."
)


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


def load_lipids(conn, dataset_id):
    ids = {}
    n_reused, n_created = 0, 0
    all_specs = {**NEW_LIPID_SPECS, **REUSED_LIPID_SPECS}
    for key, spec in all_specs.items():
        existing = find_existing_lipid(conn, spec["aliases"])
        if existing:
            ids[key] = existing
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
    print(f"  lipids: {n_reused} reused from existing database rows, {n_created} newly created "
          f"(L14 and L15 stored name-only - no IUPAC name given in this paper; see module docstring).")
    return ids


def create_formulation(conn, dataset_id, pub_id, ion_id, helper_id, peg_id, sterol_id,
                        formulation_id, notes):
    conn.execute(
        """INSERT OR IGNORE INTO formulations
               (formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                mixing_method, aqueous_buffer, dialysis_buffer, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (
            formulation_id, dataset_id, pub_id, ion_id, helper_id, peg_id, sterol_id,
            _MOLAR["ionizable_mol_pct"], _MOLAR["helper_mol_pct"], _MOLAR["sterol_mol_pct"],
            _MOLAR["peg_mol_pct"], _MIXING, _AQUEOUS, _DIALYSIS, notes,
        ),
    )


def load_formulations(conn, dataset_id, pub_id, lipid_ids):
    formulation_ids = {}

    for code in ["L14", "L15", "L24", "L30"]:
        fid = f"Masarwy2025_{code}_cLNP"
        create_formulation(
            conn, dataset_id, pub_id, lipid_ids[code], lipid_ids["DSPC"],
            lipid_ids["PEG-DMG"], lipid_ids["Cholesterol"], fid,
            notes=(
                "Screening-phase cLNP (Figures 2-3): Cas9 mRNA + sgRNA "
                "co-encapsulated, no antibody conjugation. Not carried "
                "forward past the lipid screen - L31 was selected as lead."
            ),
        )
        formulation_ids[code] = fid

    fid = "Masarwy2025_L31_naked"
    create_formulation(
        conn, dataset_id, pub_id, lipid_ids["L31"], lipid_ids["DSPC"],
        lipid_ids["PEG-DMG"], lipid_ids["Cholesterol"], fid,
        notes=(
            "Lead lipid from the L14/L15/L24/L30/L31 screen (Figure 3): "
            "maximal SOX2 knockout with a 68% indel score by Sanger "
            "sequencing (text) at 10 ug/mL, 48h. Used both for its own "
            "screening data point and as the unconjugated ('naked') "
            "baseline in Figures 4-5 - no antibody attached via ASSET."
        ),
    )
    formulation_ids["L31_naked"] = fid

    fid = "Masarwy2025_L31_iso"
    create_formulation(
        conn, dataset_id, pub_id, lipid_ids["L31"], lipid_ids["DSPC"],
        lipid_ids["PEG-DMG"], lipid_ids["Cholesterol"], fid,
        notes=(
            "L31-cLNPs coated with rat IgG2a isotype-control antibody "
            "(clone 2A3, BioXCell) via the ASSET (anchored secondary "
            "enabling targeting) linker, ~1:1 ASSET:mAb weight ratio, "
            "~100% bio-conjugation efficiency (Methods). Non-targeting "
            "control for the anti-EGFR arm; called 'I-' (I-sgSOX2, "
            "I-sgNC) in the paper. " + _TOXICITY_NOTE
        ),
    )
    formulation_ids["L31_iso"] = fid

    fid = "Masarwy2025_L31_EGFR"
    create_formulation(
        conn, dataset_id, pub_id, lipid_ids["L31"], lipid_ids["DSPC"],
        lipid_ids["PEG-DMG"], lipid_ids["Cholesterol"], fid,
        notes=(
            "L31-cLNPs coated with anti-human EGFR mAb (clone ICR10, "
            "Bio-Rad) via ASSET, same conjugation protocol as the "
            "isotype control above. Active-targeting arm; called 'T-' "
            "(T-sgSOX2, T-sgNC) in the paper. IT injection into UMSCC-104 "
            "xenografts inhibited tumor growth ~90% vs I-sgNC and gave "
            "100% (10/10) survival to >84 days. " + _TOXICITY_NOTE
        ),
    )
    formulation_ids["L31_EGFR"] = fid

    return formulation_ids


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


# Figure 2C-F: screening panel, all 5 lipids, "naked" (pre-conjugation).
# Chart-estimated (no source-data file for this paper - see docstring).
# (formulation_key, size_nm, pdi, zeta_mv, encaps_pct)
PHYS_FIG2CF_SCREEN = [
    ("L14", 86, 0.09, 1.3, 86),
    ("L15", 93, 0.08, 3.7, 85),
    ("L24", 85, 0.11, 1.0, 83),
    ("L30", 97, 0.10, -1.5, 89),
    ("L31_naked", 88, 0.08, 1.0, 87),
]

# Figure 4B-D: naked/iso/EGFR-L31 re-characterization after (or absent)
# ASSET conjugation. Chart-estimated. Encapsulation % not reported again
# in Figure 4 (None).
PHYS_FIG4BD_TARGETED = [
    ("L31_naked", 79, 0.10, 0.088, None),
    ("L31_iso", 90, 0.19, 0.088, None),
    ("L31_EGFR", 89, 0.18, 0.077, None),
]


def load_physicochemical_measurements(conn, dataset_id, formulation_ids):
    n = 0
    for code, size, pdi, zeta, encaps in PHYS_FIG2CF_SCREEN:
        n += _insert_measurement(conn, dataset_id, formulation_ids[code],
                                  size, pdi, zeta, encaps, "Fig2C-F")
    for code, size, pdi, zeta, encaps in PHYS_FIG4BD_TARGETED:
        n += _insert_measurement(conn, dataset_id, formulation_ids[code],
                                  size, pdi, zeta, encaps, "Fig4B-D")
    return n


def _experiment_exists(conn, formulation_id, value_name, delivery_target, cargo_type, dose):
    # Same natural key as load_onuma_2024.py: formulation + value_name +
    # delivery_target + cargo_type + dose. NOT keyed on notes (free text).
    dose_clause = "dose IS ?" if dose is None else "dose = ?"
    row = conn.execute(
        f"SELECT 1 FROM experiments WHERE formulation_id = ? AND value_name = ? "
        f"AND delivery_target = ? AND cargo_type = ? AND {dose_clause}",
        (formulation_id, value_name, delivery_target, cargo_type, dose),
    ).fetchone()
    return row is not None


def _insert_experiment(conn, dataset_id, pub_id, formulation_id, cargo_type, target_gene,
                        model_type, delivery_target, route, dose, dose_unit,
                        value_name, value, replicate_label, notes):
    if _experiment_exists(conn, formulation_id, value_name, delivery_target, cargo_type, dose):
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


_CARGO_SOX2 = "Cas9 mRNA + sgSOX2 (co-encapsulated)"
_CARGO_YAP1 = "Cas9 mRNA + sgYAP1 (co-encapsulated, positive editing/viability control)"
_CARGO_NC = "Cas9 mRNA + sgNC (co-encapsulated, scramble/non-targeting control)"
_CARGO_GFP = "GFP mRNA (reporter, no Cas9/sgRNA)"


def load_experiments(conn, dataset_id, pub_id, formulation_ids):
    n = 0
    IT = "IT (intratumoral)"

    # --- Figure 3A: viability at the 10 ug/mL endpoint (in vitro,
    # UMSCC-104, 72h post-transfection), normalized to sgYAP1-cLNP
    # control = 100%. Chart-estimated. Only the 10 ug/mL point is loaded
    # (see docstring) - it's the concentration used for everything after.
    VIAB_10UGML = {"L14": 58, "L15": 50, "L24": 62, "L30": 60, "L31_naked": 8}
    for code, val in VIAB_10UGML.items():
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[code], _CARGO_SOX2, "SOX2",
            "UMSCC-104 (HNSCC)", "in vitro", None, 10, "ug/mL total RNA",
            "% of live cells (normalized to sgYAP1-cLNP control, 72h)", val, "n=3",
            "Figure 3A, chart-estimated (10 ug/mL endpoint only - full 1-10 "
            "ug/mL dose-response not transcribed, see module docstring). "
            "L31 gave the largest viability reduction of the 5 lipids; text "
            "states L14/L15/L24/L30 all showed '~50% reduction only'.",
        )

    # --- Figure 3B: SOX2 gene-editing screening, 10 ug/mL, 48h,
    # Sanger/ICE. L31's value is the one number the text states exactly
    # (68%); the other 4 are chart-estimated and may not be internally
    # consistent with L31's bar height as I read it - flagged explicitly.
    EDIT_SCREEN = {"L14": 65, "L15": 60, "L24": 40, "L30": 65, "L31_naked": 68}
    for code, val in EDIT_SCREEN.items():
        is_text_stated = code == "L31_naked"
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[code], _CARGO_SOX2, "SOX2",
            "UMSCC-104 (HNSCC)", "in vitro", None, 10, "ug/mL total RNA",
            "% SOX2 gene editing (Sanger/ICE, screening, 48h)", val, "n=3",
            ("Figure 3B; value stated exactly in main text ('68% indel score "
             "by Sanger sequencing, 48h post-transfection')."
             if is_text_stated else
             "Figure 3B, chart-estimated. NOTE: as read from the printed bar "
             "chart this lipid's bar looked similar in height to the other "
             "non-L31 lipids, which is in tension with the main text's claim "
             "that L31 gave 'the maximal SOX2 gene disruption' among the 5 - "
             "double-check against the actual figure if precision matters."),
        )

    # --- Figure 4E vs 4F: naked/iso/EGFR-L31 comparison, 10 ug/mL, 72h.
    # EGFR value taken from Figure 4F's exact indel breakdown (100 - 34%
    # WT = 66%) rather than Figure 4E's own chart-read (~67%, consistent
    # to within rounding) since 4F gives an exact number for the same
    # measurement - see docstring. naked/iso are chart-estimated from 4E.
    n += _insert_experiment(
        conn, dataset_id, pub_id, formulation_ids["L31_naked"], _CARGO_SOX2, "SOX2",
        "UMSCC-104 (HNSCC)", "in vitro", None, 10, "ug/mL total RNA",
        "% SOX2 gene editing (Sanger/ICE, naked/iso/EGFR comparison, 72h)",
        47, "n=3", "Figure 4E, chart-estimated.",
    )
    n += _insert_experiment(
        conn, dataset_id, pub_id, formulation_ids["L31_iso"], _CARGO_SOX2, "SOX2",
        "UMSCC-104 (HNSCC)", "in vitro", None, 10, "ug/mL total RNA",
        "% SOX2 gene editing (Sanger/ICE, naked/iso/EGFR comparison, 72h)",
        60, "n=3", "Figure 4E, chart-estimated.",
    )
    n += _insert_experiment(
        conn, dataset_id, pub_id, formulation_ids["L31_EGFR"], _CARGO_SOX2, "SOX2",
        "UMSCC-104 (HNSCC)", "in vitro", None, 10, "ug/mL total RNA",
        "% SOX2 gene editing (Sanger/ICE, naked/iso/EGFR comparison, 72h)",
        66, "n=3",
        "Figure 4F exact breakdown: WT (unedited) 34%, so edited = 66% "
        "(insertion +1: 55%, deletion -8: 8%, deletion -24: 1%). Consistent "
        "with Figure 4E's own chart-read of ~67% for this same group.",
    )

    # --- Figure 5C: in vivo cellular uptake, %GFP+ of CD44+ tumor cells,
    # 24h post single IT injection of GFP-mRNA-LNPs (1 mg/kg), flow
    # cytometry. Chart-estimated.
    GFP_CD44 = {"L31_naked": 3.5, "L31_iso": 5.5, "L31_EGFR": 9.5}
    for code, val in GFP_CD44.items():
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[code], _CARGO_GFP, None,
            "UMSCC-104 xenograft (FoxN1 nude mouse)", "tumor (CD44+ cells)", IT,
            1, "mg/kg", "%GFP+ of CD44+ tumor cells (flow cytometry, 24h post-IT)",
            val, "n=3", "Figure 5C, chart-estimated.",
        )

    # --- Figure 6B/C: in vivo SOX2 editing, 5 days post single IT
    # injection (1 mg/kg), Sanger/ICE on dissociated tumor cells.
    # Text-stated values only (I-sgSOX2 not given a number - 'no editing
    # in all other treatment groups' - loaded as 0).
    EDIT_IN_VIVO = [
        ("L31_EGFR", _CARGO_SOX2, "SOX2", 17,
         "Text: 'facilitated ~17% gene editing in the SOX2 locus (Figure 6B,C)'."),
        ("L31_EGFR", _CARGO_NC, "SOX2 (non-targeting control guide)", 4,
         "Text: 'less than 5% gene editing was detected in T-sgNC-cLNP'; "
         "4% used as an approximate stand-in for the stated '<5%' bound."),
        ("L31_iso", _CARGO_SOX2, "SOX2", 0,
         "Text: 'no editing in all other treatment groups' (i.e. I-sgSOX2)."),
        ("L31_iso", _CARGO_NC, "SOX2 (non-targeting control guide)", 0,
         "Text: 'no editing in all other treatment groups' (i.e. I-sgNC)."),
    ]
    for code, cargo, target, val, note in EDIT_IN_VIVO:
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[code], cargo, target,
            "UMSCC-104 xenograft (FoxN1 nude mouse)", "tumor", IT, 1, "mg/kg",
            "% SOX2 gene editing (Sanger/ICE, 5 days post single IT injection)",
            val, "n/a (pooled tumor gDNA per group per Methods)", note,
        )

    # --- Figure 6H: tumor volume at week 6 of the triple-dose efficacy
    # study (days 10/17/23 injections, 1 mg/kg each). Chart-estimated.
    TUMOR_VOL_WK6 = [
        ("L31_EGFR", _CARGO_SOX2, "SOX2", 90,
         "Figure 6H, chart-estimated. Text: T-sgSOX2 inhibited tumor growth "
         "by 90% vs I-sgNC, sustained >12 weeks."),
        ("L31_iso", _CARGO_SOX2, "SOX2", 350, "Figure 6H, chart-estimated (I-sgSOX2)."),
        ("L31_EGFR", _CARGO_NC, "SOX2 (non-targeting control guide)", 580,
         "Figure 6H, chart-estimated (T-sgNC)."),
        ("L31_iso", _CARGO_NC, "SOX2 (non-targeting control guide)", 700,
         "Figure 6H, chart-estimated (I-sgNC)."),
    ]
    for code, cargo, target, val, note in TUMOR_VOL_WK6:
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[code], cargo, target,
            "UMSCC-mCherry xenograft (FoxN1 nude mouse)", "tumor", IT, 1, "mg/kg",
            "tumor volume at week 6 (mm3)", val, "n=10/group (n=5 for PBS, not loaded)", note,
        )

    # --- Figure 6I / text: survival at week 6, only the two percentages
    # given exactly as text (see docstring for why the other 3 arms
    # aren't loaded).
    SURVIVAL_WK6 = [
        ("L31_EGFR", _CARGO_SOX2, "SOX2", 100,
         "Text: 'all ten (100%) mice surviving beyond 42 days' (T-sgSOX2)."),
        ("L31_iso", _CARGO_NC, "SOX2 (non-targeting control guide)", 40,
         "Text: '4 mice (40%) in I-sgNC-LNPs surviving until the end of "
         "the six weeks'."),
    ]
    for code, cargo, target, val, note in SURVIVAL_WK6:
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[code], cargo, target,
            "UMSCC-mCherry xenograft (FoxN1 nude mouse)", "tumor", IT, 1, "mg/kg",
            "% survival at week 6", val, "n=10/group", note,
        )

    return n


# =======================================================================
# DATA: sgRNA sequences + PCR primers (Methods "RNA Sequences" /
# "Sanger Analysis of Gene Editing")
# =======================================================================
SGRNA_SEQUENCES = [
    dict(sgrna_id="sgSOX2-A_Masarwy2025", target_sequence="CGTTCATCGACGAGGCTAAG",
         pam=None, target_gene="SOX2 (selected guide - best editing, used for all cLNP work)"),
    dict(sgrna_id="sgSOX2-B_Masarwy2025", target_sequence="GATGAAGTACACGCTGCCGG",
         pam=None, target_gene="SOX2 (screened, not selected)"),
    dict(sgrna_id="sgSOX2-C_Masarwy2025", target_sequence="CTCACGTCGTAGCGGTGCAT",
         pam=None, target_gene="SOX2 (screened, not selected)"),
    dict(sgrna_id="sgYAP1_Masarwy2025", target_sequence="TCGAACATGCTGTGGAGTCA",
         pam=None, target_gene="YAP1 (positive editing/viability control)"),
]

# Sanger genotyping primers for the SOX2 locus. The Methods text gives
# one forward primer and TWO reverse primers ("Reverse: ..., or Reverse:
# ...") without disambiguating which pairs with which amplicon size -
# stored as two primer-pair rows sharing the same forward primer.
PCR_PRIMERS = [
    dict(primer_name="HsSOX2_locus_set1_Masarwy2025",
         forward_primer="GATGGAGAAGGAGGGCAGTGAAGCC",
         reverse_primer="TCAAGTCCGAGGCCAGCACTC",
         purpose="PCR amplification of the SOX2 locus prior to Sanger sequencing / ICE indel analysis"),
    dict(primer_name="HsSOX2_locus_set2_Masarwy2025",
         forward_primer="GATGGAGAAGGAGGGCAGTGAAGCC",
         reverse_primer="GGATAAGTACACGCTGCCGGG",
         purpose="PCR amplification of the SOX2 locus prior to Sanger sequencing / ICE indel analysis "
                 "(alternate reverse primer given in Methods alongside set1, disambiguation not stated)"),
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

        dataset_id = get_or_create_source_dataset(conn)
        pub_id = get_or_create_publication(conn)
        print(f"  source_dataset = {dataset_id!r}, publication_id = {pub_id}")

        lipid_ids = load_lipids(conn, dataset_id)

        formulation_ids = load_formulations(conn, dataset_id, pub_id, lipid_ids)
        print(f"  {len(set(formulation_ids.values()))} formulations ensured "
              f"(4 screening-only + naked/iso/EGFR L31).")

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