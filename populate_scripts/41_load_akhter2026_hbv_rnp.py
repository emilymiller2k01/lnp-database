#!/usr/bin/env python3
"""
load_akhter2026_hbv_rnp.py

Loads Akhter et al. 2026 (Virus Research 363:199682, DOI
10.1016/j.virusres.2025.199682) -- "Optimization of lipid nanoparticles
loaded with ribonucleoprotein-oligonucleotide complexes for in vivo
delivery of a CRISPR/Cas9 system targeting hepatitis B virus" -- as a
BRAND-NEW dataset (this paper has not been loaded before). Unlike
load_lu2025_efficacy_data.py, this script creates new source_datasets,
publications, lipids, and formulations rows, not just new experiments.

THREE Cas9-RNP-loaded LNP formulations are covered, tested sequentially in
persistently HBV genotype-C-infected humanized uPA/SCID chimeric mice,
each against its own LNP/GFP/Cas9 control arm (n=3/arm, IV tail vein,
0.2 mg WJ11 (or GFP) gRNA/mL dosing solution, 10 mL/kg, once daily x14d):
  1. CL4H6            -- no anti-HBV effect
  2. CL4F11_epsilon-3  -- marginal/mixed effect (hepatic HBV DNA/cccDNA
                          numerically HIGHER than control at day 14)
  3. CL4F11_zeta-2     -- the paper's positive result: significant serum
                          HBV reductions on days 5/7/10 (p<0.05, printed
                          p-values used directly, not chart-estimated),
                          plus WJ11 sgRNA heat-treated at 70C/10min before
                          RNP formation (a methods difference from the
                          other two, captured in formulations.notes).

WHAT'S LOADED (all exact, printed/tabulated values -- nothing read off a
chart, consistent with this project's rule against chart-estimation):
  - 3 formulations (lipids table: CL4H6, CL4F11_epsilon-3, CL4F11_zeta-2 as
    ionizable; DSPC/Cholesterol/PEG-DMG as helper/sterol/peg -- reusing the
    DSPC/Cholesterol SMILES already established by get_or_create_lipid()'s
    canonical_smiles-based cross-dataset dedup, same pattern as
    load_bend_lnp_2025.py). Lipid mol ratio 50:10:40:3.5 is stated
    EXPLICITLY only for CL4H6 (Methods 2.1); Methods 2.2/2.3 say the other
    two LNPs were "prepared using the same procedure...except [lipid] was
    used instead of CL4H6" -- read here as the same molar ratio, flagged
    as such in formulations.notes rather than silently assumed.
  - 6 physicochemical_measurements rows: each formulation x 2 sgRNA arms
    (WJ11 anti-HBV vs eGFP control), from Supplementary Table 1 (mmc1.docx).
    NOTE ON HOW THIS TABLE WAS READ: python-docx's table-parser only
    cleanly captured the CL4H6 rows; the CL4F11_epsilon-3/zeta-2 rows were
    embedded as text-box paragraphs, extracted separately and reconciled by
    hand against the header's column order (Enclosed% / diameter(nm) / PdI
    / zeta(mV) / RNP(ug/uL)) -- see the READING NOTES block below for the
    exact source paragraphs, so this is auditable rather than a black box.
  - 2 sgrna_sequences rows (WJ11, GFP-control) with exact printed sequences
    and HBV/GFP genome nt coordinates (Methods 2.1). PAM left NULL: Fig. 8B
    labels a "PAM" position on the diagram but the 3-nt PAM sequence itself
    is not given as text anywhere in the paper, so it isn't guessed here.
  - 2 pcr_primers rows: the T7E1/cloning primer pair (HBV-794F/HBV-2051R,
    Methods 2.5) and the HBV cccDNA TaqMan qPCR primer pair (probe sequence
    folded into `purpose` since pcr_primers has no dedicated probe column).
  - experiments rows, per formulation:
      * days_HBV_infected_before_treatment (68 / 110 / 70 -- exact, stated)
      * serum_HBV_copies_per_mL_day7_pretreatment_min/max (the printed
        range before dosing began, e.g. "0.18-4.5x10^8")
      * dose_mg_WJ11_gRNA_per_kg = 2.0, computed directly from the stated
        0.2 mg/mL x 10 mL/kg dosing (arithmetic on printed values, not an
        estimate -- flagged as loader-computed in notes)
    plus, CL4F11_zeta-2 ONLY (the only arm with printed quantitative
    comparisons to control):
      * p_value_serum_HBV_ratio_vs_control at days 1/3/5/7/10/14 (Fig. 6C,
        printed on the chart itself)
      * p_value_hepatic_HBV_DNA_d14_vs_control (Fig. 6D)
      * p_value_hepatic_cccDNA_d14_vs_control (Fig. 6E)
      * p_value_serum_HBsAg_d14_vs_control / p_value_serum_HBcrAg_d14_vs_control
        (Fig. 6F)
      * significant_at_0.05 flag (0/1) alongside each p-value above,
        loader-computed from the printed p-value, not itself printed
      * T7E1 clone-level genome-editing data (Fig. 8B, liver DNA, day 14):
        13 clones analyzed; deletion_start_nt/deletion_end_nt for clones
        #7, #9 (two disjoint deleted segments -> 2 pairs of rows), #14; and
        mutation_position_nt for clones #10, #15, #16 (each with the exact
        substitution in notes). Plus n_HBV_clones_analyzed=13 and a
        loader-computed pct_clones_with_edit = 6/13*100, clearly flagged
        as computed (not printed) in its notes.
      * per-mouse serum human-albumin (hAlb) longitudinal data from
        Supplementary Table 2 (mmc2.docx): all 3 formulations x 2 arms x 3
        mice x 7 timepoints (days -1,1,3,5,7,10,14) -- value_name encodes
        the day, replicate_label the mouse number. This IS loaded for all
        three formulations (mmc2 covers all three), not just CL4F11_zeta-2.

DELIBERATELY EXCLUDED:
  - Raw serum HBV DNA / BW / serum albumin / ALT time-series values for
    Fig. 2B/3, 4B/5, 6B/7 -- these are bar/line charts with no printed
    values (only the CL4F11_zeta-2 arm's p-values happen to be printed on
    top of its chart; the underlying bar heights are not).
  - The "target cleavage efficiency 47.43%, Cas9 encapsulation efficiency
    84%, delivery efficiency 27%" figures in Methods 2.1 -- these are
    EXPLICITLY ATTRIBUTED to a DIFFERENT paper (Onuma, Sato & Harashima
    2023, J. Control. Release) and describe a different RNP-ssODN LNP
    system, not this paper's own CL4H6/CL4F11 measurements. Loading them
    under this dataset would misattribute someone else's numbers as
    Akhter 2026's. Left out entirely.
  - Supplementary Table 2's per-group average/SD/"minimum value during
    experiment" columns -- redundant with (derivable from) the per-mouse
    rows loaded here; skipped to avoid double-counting in any aggregate
    stats run over this table later. Ask if you want them added separately.
  - The "100 mg/patient human-equivalent dose" figure (Discussion) -- a
    cross-species dose translation/discussion point, not a measured value
    with a clean formulation_id/organism anchor in this schema.

READING NOTES -- mmc1.docx (Supplementary Table 1) reconciliation:
  python-docx parsed ONE clean `document.tables[0]` with only the CL4H6
  rows. The CL4F11_epsilon-3 and CL4F11_zeta-2 rows exist in the same file
  but as free-floating paragraph text (likely a text-box/shape in the
  original .docx that python-docx flattens to paragraphs, not table cells),
  interleaved in this exact body order:
    para: "     WJ11    76.3    153    0.08   3.1   0.200"
    para: "CL4F11_e-3"
    para: "     eGFP    71.5    149    0.06   2.8   0.200"
    para: "___________" (separator)
    para: "     WJ11    83.8    122    0.19   3.3   0.462"
    para: "CL4F11_z-2"
    para: "     eGFP    84.7    119    0.17   3.2   0.431"
  i.e. the LNP-name label paragraph sits BETWEEN its own two data rows
  (WJ11 row above, eGFP row below) rather than above both -- almost
  certainly a text-box anchor/z-order artifact of the original layout, not
  a meaningful ordering. Column order matches the CL4H6 table's header
  (Enclosed% / diameter(nm) / PdI / zeta(mV) / RNP(ug/uL)) exactly, so
  values are mapped positionally. Re-verified directly from the docx body
  XML (not just python-docx's higher-level accessors) before writing this
  script -- see the paragraph dump in this session's history if this ever
  needs re-checking against the source file.

READING NOTES -- mmc2.docx (Supplementary Table 2) naming quirk:
  The file's SECOND table block is headed "Supplementary Table 2-2" but
  its treatment-group labels read "CL4F11_e-3 LNP/..." (i.e. it's actually
  the epsilon-3 data, mislabeled with the "2-2" header meant for the next
  block). The THIRD, separate table in the same file is unlabeled as
  "2-2" or "2-3" in this script's reading but its group column reads
  "CL4F11_z-3 LNP/..." -- almost certainly the same zeta-2/zeta-3 subscript
  inconsistency seen elsewhere in this paper (mirrors the "F52 vs F53"
  typo pattern already resolved once before in the Lu2025 dataset in this
  same database). Resolved here as CL4F11_zeta-2 -- the only zeta-subscript
  LNP named anywhere else in the paper (main text, mmc1, Fig. 1-8) is
  zeta-2, and the mouse/arm structure (3 formulations x 2 arms x 3 mice)
  matches exactly. If a future supplementary erratum specifically
  distinguishes a zeta-3 from zeta-2, revisit this.

Idempotent: lipids dedup via get_or_create_lipid() (canonical_smiles first,
common_name+source_dataset fallback -- identical helper to
load_bend_lnp_2025.py); formulations/publications/source_datasets keyed on
their natural-key columns (INSERT OR IGNORE / existence check);
physicochemical_measurements deduped on (formulation_id,
batch_or_replicate_label); experiments deduped on (formulation_id,
value_name, replicate_label, delivery_target); sgrna_sequences on
sgrna_id (PK); pcr_primers on (primer_name, source_dataset).

Usage:
    python 41_load_akhter2026_hbv_rnp.py /scratch/em3g20/lnp_data/lnp.db --dry-run
    python 41_load_akhter2026_hbv_rnp.py /scratch/em3g20/lnp_data/lnp.db
"""

import argparse
import sqlite3

DATASET_ID = "akhter2026_hbv_rnp_lnp"
DOI = "10.1016/j.virusres.2025.199682"
TITLE = ("Optimization of lipid nanoparticles loaded with ribonucleoprotein-"
         "oligonucleotide complexes for in vivo delivery of a CRISPR/Cas9 "
         "system targeting hepatitis B virus")
JOURNAL = "Virus Research"
YEAR = 2026
AUTHORS = ("Akhter R, Kitab B, Kayesh MEH, Shimizu R, Onuma H, Yamamoto N, "
           "Ogawa S, Sugiyama M, Tanaka Y, Sato Y, Kohara M, Tsukiyama-Kohara K")
URL = "https://doi.org/10.1016/j.virusres.2025.199682"

F_CL4H6 = "Akhter2026_CL4H6"
F_E3 = "Akhter2026_CL4F11e3"      # CL4F11_epsilon-3
F_Z2 = "Akhter2026_CL4F11z2"      # CL4F11_zeta-2

ROUTE = "iv"
INOCULUM_DOSE = 2e5
INOCULUM_DOSE_UNIT = "HBV genotype C_AT copies/mouse"
GRNA_DOSE = 2.0
GRNA_DOSE_UNIT = "mg WJ11 (or GFP) gRNA/kg (loader-computed: 0.2 mg/mL x 10 mL/kg, as stated in Methods 2.4)"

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
"""


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ---------------------------------------------------------------------
# Lipid dedup helper -- identical pattern to load_bend_lnp_2025.py's
# get_or_create_lipid(): reuse globally by canonical_smiles when known,
# else fall back to a (common_name, source_dataset)-scoped row so this
# script's own re-runs don't duplicate SMILES-less lipids.
# ---------------------------------------------------------------------
def get_or_create_lipid(conn, dataset_id, common_name, lipid_class, lipid_code=None,
                         smiles=None, molecular_weight=None, dry_run=False):
    canon = smiles if smiles else None
    if canon:
        row = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,)).fetchone()
        if row:
            return row[0]
    row = conn.execute(
        "SELECT lipid_id FROM lipids WHERE common_name = ? AND source_dataset = ?",
        (common_name, dataset_id),
    ).fetchone()
    if row:
        return row[0]
    if dry_run:
        print(f"    [DRY RUN] would insert lipid: {common_name}")
        return None
    try:
        cur = conn.execute(
            """INSERT INTO lipids (smiles, canonical_smiles, lipid_class, common_name,
                   lipid_code, molecular_weight, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?, ?)""",
            (smiles or "", canon, lipid_class, common_name, lipid_code, molecular_weight, dataset_id),
        )
        return cur.lastrowid
    except sqlite3.IntegrityError:
        if canon:
            row = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,)).fetchone()
            if row:
                return row[0]
        raise


def get_or_create_publication(conn, dry_run=False):
    row = conn.execute("SELECT publication_id FROM publications WHERE doi = ?", (DOI,)).fetchone()
    if row:
        return row[0]
    if dry_run:
        print("    [DRY RUN] would insert publications row")
        return None
    cur = conn.execute(
        "INSERT INTO publications (doi, title, journal, year, authors, url) VALUES (?,?,?,?,?,?)",
        (DOI, TITLE, JOURNAL, YEAR, AUTHORS, URL),
    )
    return cur.lastrowid


def get_or_create_source_dataset(conn, dry_run=False):
    row = conn.execute("SELECT 1 FROM source_datasets WHERE dataset_id = ?", (DATASET_ID,)).fetchone()
    if row:
        return
    if dry_run:
        print("    [DRY RUN] would insert source_datasets row")
        return
    conn.execute(
        """INSERT INTO source_datasets (dataset_id, dataset_name, source_url, local_path,
               file_format, description, n_records)
           VALUES (?,?,?,?,?,?,?)""",
        (DATASET_ID, "Akhter et al. 2026 -- HBV/Cas9-RNP LNP (Virus Research)", URL,
         "main.pdf + mmc1.docx + mmc2.docx (user-uploaded)", "PDF+DOCX",
         "3 Cas9-RNP-loaded LNP formulations (CL4H6, CL4F11_epsilon-3, CL4F11_zeta-2) "
         "targeting HBV cccDNA via WJ11 sgRNA, tested in vivo in HBV genotype-C-infected "
         "humanized uPA/SCID chimeric mice. CL4F11_zeta-2 (heat-treated WJ11) is the "
         "paper's positive result.", None),
    )


def get_or_create_formulation(conn, formulation_id, publication_id, ionizable_id,
                               helper_id, peg_id, sterol_id, mixing_method,
                               aqueous_buffer, dialysis_buffer, notes, dry_run=False):
    row = conn.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (formulation_id,)).fetchone()
    if row:
        return
    if dry_run:
        print(f"    [DRY RUN] would insert formulation: {formulation_id}")
        return
    conn.execute(
        """INSERT INTO formulations
           (formulation_id, source_dataset, publication_id, ionizable_lipid_id, helper_lipid_id,
            peg_lipid_id, sterol_lipid_id, ionizable_mol_pct, helper_mol_pct, sterol_mol_pct,
            peg_mol_pct, mixing_method, aqueous_buffer, dialysis_buffer, notes)
           VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
        (formulation_id, DATASET_ID, publication_id, ionizable_id, helper_id, peg_id, sterol_id,
         50.0, 10.0, 40.0, 3.5, mixing_method, aqueous_buffer, dialysis_buffer, notes),
    )


def phys_exists(conn, formulation_id, batch_label):
    return conn.execute(
        "SELECT 1 FROM physicochemical_measurements WHERE formulation_id = ? "
        "AND batch_or_replicate_label = ? LIMIT 1",
        (formulation_id, batch_label),
    ).fetchone() is not None


def experiment_exists(conn, formulation_id, value_name, replicate_label, delivery_target):
    return conn.execute(
        "SELECT 1 FROM experiments WHERE formulation_id = ? AND value_name = ? "
        "AND replicate_label IS ? AND delivery_target IS ? LIMIT 1",
        (formulation_id, value_name, replicate_label, delivery_target),
    ).fetchone() is not None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("db_path")
    p.add_argument("--dry-run", action="store_true", help="preview only, no writes")
    args = p.parse_args()

    conn = sqlite3.connect(args.db_path)
    conn.executescript(SCHEMA_SQL)

    section("Publications / source_datasets")
    publication_id = get_or_create_publication(conn, dry_run=args.dry_run)
    get_or_create_source_dataset(conn, dry_run=args.dry_run)
    print(f"  publication_id={publication_id}, source_dataset={DATASET_ID}")

    # ------------------------------------------------------------------
    # Lipids (DSPC / Cholesterol reused cross-dataset by canonical_smiles
    # if already present from an earlier dataset in this DB; the three
    # ionizable lipids and PEG-DMG have no printed SMILES in this paper,
    # so smiles=None -- stored as "" per the NOT NULL column, matching
    # load_bend_lnp_2025.py's SM-102/ALC-0315/PEG-lipid precedent).
    # ------------------------------------------------------------------
    section("Lipids")
    dr = args.dry_run
    dspc_id = get_or_create_lipid(
        conn, DATASET_ID, "DSPC", "helper", lipid_code="816-94-4",
        smiles="CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC", dry_run=dr)
    chol_id = get_or_create_lipid(
        conn, DATASET_ID, "Cholesterol", "sterol", lipid_code="57-88-5",
        smiles="CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C", dry_run=dr)
    pegdmg_id = get_or_create_lipid(
        conn, DATASET_ID, "PEG-DMG", "peg", lipid_code=None, smiles=None, molecular_weight=None, dry_run=dr)
    cl4h6_id = get_or_create_lipid(
        conn, DATASET_ID, "CL4H6", "ionizable", lipid_code=None, smiles=None, molecular_weight=None, dry_run=dr)
    cl4f11e3_id = get_or_create_lipid(
        conn, DATASET_ID, "CL4F11_epsilon-3", "ionizable", lipid_code=None, smiles=None, molecular_weight=None, dry_run=dr)
    cl4f11z2_id = get_or_create_lipid(
        conn, DATASET_ID, "CL4F11_zeta-2", "ionizable", lipid_code=None, smiles=None, molecular_weight=None, dry_run=dr)
    print(f"  DSPC={dspc_id}, Cholesterol={chol_id}, PEG-DMG={pegdmg_id}, "
          f"CL4H6={cl4h6_id}, CL4F11_e-3={cl4f11e3_id}, CL4F11_z-2={cl4f11z2_id}")

    # ------------------------------------------------------------------
    # Formulations -- 50:10:40:3.5 mol% stated explicitly only for CL4H6
    # (Methods 2.1); the other two are "same procedure...[lipid] used
    # instead of CL4H6" (Methods 2.2/2.3), read as the same ratio here,
    # flagged in notes rather than silently assumed.
    # ------------------------------------------------------------------
    section("Formulations")
    MIXING = "microfluidic (PDMS iLiNP device, 1 mm width; 2.0 mL/min total, 0.20 mL/min lipid/EtOH : 1.80 mL/min aqueous)"
    AQ_BUF = "RNP-ssODN diluted to 160 nM in 20 mM MES, 50 mM NaCl, pH 6.0"
    DIAL_BUF = "20 mM Tris-HCl pH 7.4, 9% sucrose (dialysis), then concentrated by ultrafiltration (100 kDa MWCO)"
    get_or_create_formulation(
        conn, F_CL4H6, publication_id, cl4h6_id, dspc_id, pegdmg_id, chol_id, MIXING, AQ_BUF, DIAL_BUF,
        "CL4H6/DSPC/Chol/PEG-DMG = 50:10:40:3.5 mol% (Methods 2.1, printed explicitly). "
        "Encapsulation 82.3-85.5% (Results text); WJ11/eGFP-specific values in "
        "physicochemical_measurements. No anti-HBV effect observed in vivo.", dry_run=dr)
    get_or_create_formulation(
        conn, F_E3, publication_id, cl4f11e3_id, dspc_id, pegdmg_id, chol_id, MIXING, AQ_BUF, DIAL_BUF,
        "CL4F11_epsilon-3/DSPC/Chol/PEG-DMG -- mol ratio NOT independently stated; Methods 2.2 "
        "says 'prepared using the same procedure as...CL4H6 LNPs except that CL4F11_e-3 was "
        "used instead of CL4H6', read here as the same 50:10:40:3.5 ratio (flagged, not silently "
        "assumed). Marginal effect: improved absolute serum HBV to some degree but no significant "
        "effect vs. control; hepatic HBV DNA/cccDNA numerically HIGHER than control at day 14.", dry_run=dr)
    get_or_create_formulation(
        conn, F_Z2, publication_id, cl4f11z2_id, dspc_id, pegdmg_id, chol_id, MIXING, AQ_BUF, DIAL_BUF,
        "CL4F11_zeta-2/DSPC/Chol/PEG-DMG -- same ratio caveat as CL4F11_epsilon-3 above. "
        "KEY METHODS DIFFERENCE: WJ11 sgRNA was heat-treated (70C, 10 min) before RNP formation "
        "to obtain a monomeric, secondary-structure-fixed sgRNA (Methods 2.3) -- not done for the "
        "other two formulations. This is the paper's positive result (significant serum HBV "
        "reduction days 5/7/10, p<0.05).", dry_run=dr)

    # ------------------------------------------------------------------
    # sgRNA sequences
    # ------------------------------------------------------------------
    section("sgRNA sequences")
    for sgrna_id, seq, target_gene in [
        ("Akhter2026_WJ11", "ACUGUUCAAGCCUCCAAGCU", "HBV cccDNA (genotype C, nt 1859-1878; Kayesh et al. 2020)"),
        ("Akhter2026_GFP_control", "GAGCUGGACGGCGACGUAAA", "eGFP (nt 52-71)"),
    ]:
        if conn.execute("SELECT 1 FROM sgrna_sequences WHERE sgrna_id = ?", (sgrna_id,)).fetchone():
            continue
        if args.dry_run:
            print(f"    [DRY RUN] would insert sgrna_sequences row: {sgrna_id}")
            continue
        conn.execute(
            "INSERT INTO sgrna_sequences (sgrna_id, target_sequence, pam, target_gene, publication_id, source_dataset) "
            "VALUES (?,?,?,?,?,?)",
            (sgrna_id, seq, None, target_gene, publication_id, DATASET_ID),
        )
    print("  2 sgRNA rows (WJ11, GFP control) -- PAM left NULL, not printed as text anywhere in the paper.")

    # ------------------------------------------------------------------
    # PCR primers
    # ------------------------------------------------------------------
    section("PCR primers")
    primers = [
        ("Akhter2026_T7E1_HBV794F_2051R", "CCTCTATTACCAATTTTCTTTTGTC", "GAGGAGAACAATGTTCCGGAGACT",
         "T7E1 assay + PCR cloning/sequencing of HBV genome-editing region (nt 794-2051), Phusion polymerase"),
        ("Akhter2026_cccDNA_qPCR_1519S25_1886R25", "ACGGGGCGCACCTCTCTTTACGCGG", "CAAGGCACAGCTTGGAGGCTTGAAC",
         "TaqMan qPCR for HBV cccDNA. Probe (no dedicated column in this schema): "
         "HBV cccDNA-1575 S26FT, 5'-6-FAM-CCGTGTGCACTTCGCTTCACCTCTGC-TAMRA-3'"),
    ]
    for name, fwd, rev, purpose in primers:
        if conn.execute("SELECT 1 FROM pcr_primers WHERE primer_name = ? AND source_dataset = ?",
                         (name, DATASET_ID)).fetchone():
            continue
        if args.dry_run:
            print(f"    [DRY RUN] would insert pcr_primers row: {name}")
            continue
        conn.execute(
            "INSERT INTO pcr_primers (primer_name, forward_primer, reverse_primer, purpose, publication_id, source_dataset) "
            "VALUES (?,?,?,?,?,?)",
            (name, fwd, rev, purpose, publication_id, DATASET_ID),
        )
    print(f"  {len(primers)} primer pairs.")

    # ------------------------------------------------------------------
    # Physicochemical measurements (Supplementary Table 1 / mmc1.docx)
    # ------------------------------------------------------------------
    section("physicochemical_measurements")
    phys_rows = [
        # formulation_id, arm, EE%, size_nm, pdi, zeta_mv, RNP_ug_per_uL
        (F_CL4H6, "WJ11", 84.0, 122.0, 0.19, 3.3, 0.200),
        (F_CL4H6, "eGFP", 85.0, 119.0, 0.18, 3.2, 0.200),
        (F_E3, "WJ11", 76.3, 153.0, 0.08, 3.1, 0.200),
        (F_E3, "eGFP", 71.5, 149.0, 0.06, 2.8, 0.200),
        (F_Z2, "WJ11", 83.8, 122.0, 0.19, 3.3, 0.462),
        (F_Z2, "eGFP", 84.7, 119.0, 0.17, 3.2, 0.431),
    ]
    n_ins, n_skip = 0, 0
    for formulation_id, arm, ee, size, pdi, zeta, rnp_conc in phys_rows:
        label = (f"sgRNA={arm} ({'anti-HBV' if arm == 'WJ11' else 'control'}); "
                 f"RNP conc {rnp_conc} ug/uL (Supplementary Table 1)")
        if phys_exists(conn, formulation_id, label):
            n_skip += 1
            continue
        n_ins += 1
        if not args.dry_run:
            conn.execute(
                """INSERT INTO physicochemical_measurements
                   (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                    encapsulation_efficiency_pct, is_synthetic, batch_or_replicate_label)
                   VALUES (?,?,?,?,?,?,0,?)""",
                (formulation_id, DATASET_ID, size, pdi, zeta, ee, label),
            )
    print(f"  {n_ins} new rows {'would be ' if args.dry_run else ''}inserted, {n_skip} already present.")

    # ------------------------------------------------------------------
    # experiments
    # ------------------------------------------------------------------
    exp_rows = []

    def add_exp(formulation_id, value_name, value, replicate_label, delivery_target,
                model_type, notes, dose=None, dose_unit=None, cargo_type="RNP", target_gene="HBV cccDNA"):
        exp_rows.append(dict(
            formulation_id=formulation_id, source_dataset=DATASET_ID, publication_id=publication_id,
            cargo_type=cargo_type, target_gene=target_gene, model_type=model_type,
            delivery_target=delivery_target, route_of_administration=ROUTE,
            dose=dose, dose_unit=dose_unit, value_name=value_name, value=value,
            unnormalized_value=None, batch_or_individual_or_barcoded=None,
            experimenter_id=None, replicate_label=replicate_label, notes=notes,
        ))

    MODEL = "humanized uPA/SCID chimeric mice, HBV genotype C_AT-infected (2x10^5 copies/mouse)"

    # -- trial-level facts, all 3 formulations ------------------------------
    trial_facts = [
        (F_CL4H6, 68, (0.18e8, 4.5e8)),
        (F_E3, 110, (1.1e8, 1.9e8)),
        (F_Z2, 70, (5.2e5, 1.4e8)),
    ]
    for fid, days_infected, (vmin, vmax) in trial_facts:
        add_exp(fid, "days_HBV_infected_before_treatment_onset", float(days_infected), None, None,
                MODEL, "Fig. 2A/4A/6A timeline -- printed exactly.", cargo_type=None, target_gene=None)
        add_exp(fid, "serum_HBV_copies_per_mL_day7_pretreatment_min", vmin, None, None,
                MODEL, "Pre-treatment (day 7) range, printed in Results/figure legend text.",
                cargo_type=None, target_gene=None)
        add_exp(fid, "serum_HBV_copies_per_mL_day7_pretreatment_max", vmax, None, None,
                MODEL, "Pre-treatment (day 7) range, printed in Results/figure legend text.",
                cargo_type=None, target_gene=None)
        add_exp(fid, "dose_mg_WJ11_gRNA_per_kg", GRNA_DOSE, None, None, MODEL,
                "Loader-computed: 0.2 mg/mL dosing solution x 10 mL/kg (Methods 2.4, printed values).",
                dose=GRNA_DOSE, dose_unit=GRNA_DOSE_UNIT, cargo_type=None, target_gene=None)

    # -- CL4F11_zeta-2 -- printed p-values (Fig. 6C/D/E/F) -------------------
    pvals_serum = {"day1": 0.106, "day3": 0.153, "day5": 0.0265, "day7": 0.0272, "day10": 0.0011, "day14": 0.106}
    for day, pv in pvals_serum.items():
        add_exp(F_Z2, "p_value_serum_HBV_ratio_vs_control", pv, f"timepoint={day}", "serum",
                MODEL, "Fig. 6C -- printed p-value on chart (LNP/WJ11/Cas9 vs LNP/GFP/Cas9, Student's t-test).")
        add_exp(F_Z2, "significant_at_0.05", 1.0 if pv < 0.05 else 0.0, f"timepoint={day}", "serum",
                MODEL, "Loader-computed flag from the printed p-value above (p<0.05).")

    fig6def = [
        ("p_value_hepatic_HBV_DNA_d14_vs_control", 0.2793, "liver", "Fig. 6D."),
        ("p_value_hepatic_cccDNA_d14_vs_control", 0.4386, "liver", "Fig. 6E."),
        ("p_value_serum_HBsAg_d14_vs_control", 0.2451, "serum", "Fig. 6F."),
        ("p_value_serum_HBcrAg_d14_vs_control", 0.2268, "serum", "Fig. 6F."),
    ]
    for value_name, pv, target, note in fig6def:
        add_exp(F_Z2, value_name, pv, "day=14", target, MODEL,
                note + " Printed p-value on chart (LNP/WJ11/Cas9 vs LNP/GFP/Cas9).")
        add_exp(F_Z2, "significant_at_0.05", 1.0 if pv < 0.05 else 0.0, f"{value_name};day=14", target,
                MODEL, "Loader-computed flag from the printed p-value above (p<0.05).")

    # -- CL4F11_zeta-2 -- T7E1 clone-level editing (Fig. 8B) -----------------
    add_exp(F_Z2, "n_HBV_clones_analyzed", 13.0, None, "liver (day 14)", MODEL,
            "Fig. 8B -- '13 HBV clones analyzed', printed.")
    add_exp(F_Z2, "pct_clones_with_edit", 100.0 * 6 / 13, None, "liver (day 14)", MODEL,
            "Loader-computed: 6 of 13 clones show a deletion or point mutation per Fig. 8B "
            "(clones #7,#9,#14 deletions; #10,#15,#16 point mutations) -- not itself a printed figure.")
    deletions = [
        ("7", 1510, 1831, None, None),
        ("9", 918, 1814, 1861, 1862),   # two disjoint deleted segments in one clone
        ("14", 1056, 1817, None, None),
    ]
    for clone, s1, e1, s2, e2 in deletions:
        seg = 1 if s2 is None else 1
        add_exp(F_Z2, "deletion_start_nt", float(s1), f"clone={clone};segment={seg}", "liver (day 14)",
                MODEL, "Fig. 8B, printed clone-level deletion coordinates.")
        add_exp(F_Z2, "deletion_end_nt", float(e1), f"clone={clone};segment={seg}", "liver (day 14)",
                MODEL, "Fig. 8B, printed clone-level deletion coordinates.")
        if s2 is not None:
            add_exp(F_Z2, "deletion_start_nt", float(s2), f"clone={clone};segment=2", "liver (day 14)",
                    MODEL, "Fig. 8B, printed clone-level deletion coordinates (second, disjoint segment).")
            add_exp(F_Z2, "deletion_end_nt", float(e2), f"clone={clone};segment=2", "liver (day 14)",
                    MODEL, "Fig. 8B, printed clone-level deletion coordinates (second, disjoint segment).")
    mutations = [("10", 1768, "T->A"), ("15", 1768, "T->A"), ("16", 2038, "A->T")]
    for clone, pos, sub in mutations:
        add_exp(F_Z2, "mutation_position_nt", float(pos), f"clone={clone}", "liver (day 14)",
                MODEL, f"Fig. 8B, printed: position {pos}, substitution {sub}.")

    # -- Per-mouse serum hAlb longitudinal data, ALL 3 formulations ----------
    # (Supplementary Table 2 / mmc2.docx). value_name encodes the day;
    # replicate_label the mouse number. Units mg/mL (footnoted in the
    # source table). Average/SD/min-during-experiment columns skipped
    # (derivable from these rows).
    albumin_data = {
        F_CL4H6: {
            "eGFP": {
                "101": {-1: 10.1, 1: 10.5, 3: 10.8, 5: 11.3, 7: 10.3, 10: 10.9, 14: 11.4},
                "102": {-1: 10.7, 1: 10.6, 3: 11.1, 5: 11.1, 7: 10.8, 10: 11.3, 14: 11.2},
                "103": {-1: 9.4, 1: 8.8, 3: 9.6, 5: 9.5, 7: 9.1, 10: 8.8, 14: 10.2},
            },
            "WJ11": {
                "201": {-1: 12.2, 1: 12.5, 3: 12.3, 5: 12.9, 7: 13.5, 10: 12.4, 14: 13.0},
                "202": {-1: 13.3, 1: 13.1, 3: 12.4, 5: 12.4, 7: 12.1, 10: 12.4, 14: 13.2},
                "203": {-1: 8.5, 1: 8.2, 3: 8.4, 5: 8.4, 7: 8.3, 10: 8.8, 14: 9.4},
            },
        },
        F_E3: {
            "eGFP": {
                "101": {-1: 9.4, 1: 9.5, 3: 9.2, 5: 9.0, 7: 8.6, 10: 8.8, 14: 7.6},
                "102": {-1: 12.1, 1: 11.7, 3: 11.6, 5: 11.7, 7: 11.3, 10: 10.7, 14: 9.2},
                "103": {-1: 10.2, 1: 10.3, 3: 9.8, 5: 9.6, 7: 9.3, 10: 9.6, 14: 7.6},
            },
            "WJ11": {
                "201": {-1: 11.3, 1: 11.4, 3: 10.9, 5: 10.7, 7: 10.7, 10: 10.3, 14: 9.2},
                "202": {-1: 10.0, 1: 10.3, 3: 9.6, 5: 10.7, 7: 9.6, 10: 9.1, 14: 8.4},
                "203": {-1: 10.6, 1: 10.5, 3: 10.4, 5: 10.3, 7: 9.8, 10: 9.8, 14: 8.4},
            },
        },
        F_Z2: {
            "eGFP": {
                "101": {-1: 10.6, 1: 11.0, 3: 11.2, 5: 11.9, 7: 11.5, 10: 10.3, 14: 10.9},
                "102": {-1: 8.6, 1: 8.7, 3: 9.0, 5: 8.4, 7: 8.9, 10: 8.4, 14: 8.8},
                "103": {-1: 10.1, 1: 10.7, 3: 10.6, 5: 9.9, 7: 9.2, 10: 7.6, 14: 7.1},
            },
            "WJ11": {
                "201": {-1: 8.8, 1: 9.4, 3: 9.1, 5: 9.0, 7: 9.3, 10: 8.6, 14: 8.4},
                "202": {-1: 10.1, 1: 11.1, 3: 11.4, 5: 11.0, 7: 11.7, 10: 10.5, 14: 11.1},
                "203": {-1: 9.0, 1: 10.5, 3: 10.4, 5: 10.3, 7: 10.3, 10: 9.5, 14: 9.9},
            },
        },
    }
    for formulation_id, arms in albumin_data.items():
        for arm, mice in arms.items():
            for mouse_no, days in mice.items():
                for day, val in days.items():
                    add_exp(formulation_id, f"serum_hAlb_mg_mL_day{day}", val, f"mouse={mouse_no}",
                            "serum" if arm == "WJ11" else "serum (GFP control arm)", MODEL,
                            "Supplementary Table 2 (mmc2.docx) -- printed per-mouse value.",
                            cargo_type=("RNP" if arm == "WJ11" else "RNP (GFP-targeting control sgRNA)"),
                            target_gene=("HBV cccDNA" if arm == "WJ11" else "GFP"))

    section("experiments rows")
    n_ins, n_skip = 0, 0
    for r in exp_rows:
        if experiment_exists(conn, r["formulation_id"], r["value_name"], r["replicate_label"], r["delivery_target"]):
            n_skip += 1
            continue
        n_ins += 1
        if not args.dry_run:
            conn.execute(
                """INSERT INTO experiments
                   (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                    model_type, delivery_target, route_of_administration, dose, dose_unit,
                    value_name, value, unnormalized_value, batch_or_individual_or_barcoded,
                    experimenter_id, replicate_label, notes)
                   VALUES (:formulation_id, :source_dataset, :publication_id, :cargo_type, :target_gene,
                           :model_type, :delivery_target, :route_of_administration, :dose, :dose_unit,
                           :value_name, :value, :unnormalized_value, :batch_or_individual_or_barcoded,
                           :experimenter_id, :replicate_label, :notes)""",
                r,
            )
    print(f"  {n_ins} new rows {'would be ' if args.dry_run else ''}inserted, {n_skip} already present (skipped).")

    if args.dry_run:
        print("\n[DRY RUN] No changes written.")
    else:
        conn.commit()
        print(f"\nCommitted.")

    conn.close()


if __name__ == "__main__":
    main()