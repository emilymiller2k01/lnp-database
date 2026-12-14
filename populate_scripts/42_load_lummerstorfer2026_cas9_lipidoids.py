#!/usr/bin/env python3
"""
load_lummerstorfer2026_cas9_lipidoids.py

Loads Lummerstorfer et al. 2026 (European Journal of Pharmaceutical
Sciences 224:107596, DOI 10.1016/j.ejps.2026.107596) -- "Lipid
nanoparticles for Cas9 ribonucleoprotein delivery: design and evaluation
of ionisable oligoamine-lipidoids" -- as a BRAND-NEW dataset.

SCOPE -- DELIBERATELY NARROW, BY REQUEST:
  This paper is a 17-lipidoid in vitro screening study (HeLa-eGFPtub
  cells + 3D spheroids; no in vivo/animal work). Unlike every other
  paper loaded into this database so far, almost ALL of its quantitative
  endpoints -- eGFP knockout %, encapsulation efficiency, hydrodynamic
  size/PDI, zeta potential, galectin-8 endosomal-escape spot counts, TNS
  pKa-titration curves, cell viability -- are presented ONLY as bar
  charts or dose-response curves (Figs. 2-9, S3-S11), with no
  accompanying printed-value table anywhere in the paper or its
  supplement. Asked explicitly, you chose "precise data only": load what
  is exactly printed, skip everything that would require reading a bar
  height or curve position off a chart. That is what this script does.
  Because of that, THIS SCRIPT DOES NOT TOUCH physicochemical_measurements
  or experiments AT ALL -- there is no printed per-formulation eGFP
  knockout/EE%/size/zeta/Gal8 number anywhere to put in those tables.
  If you later decide chart-estimation is acceptable for this one paper,
  say so and a second script can add those rows with an explicit
  "chart-estimated, not exact" flag -- deliberately not done here.

WHAT IS LOADED (all exact, printed values):
  1. lipids -- 16 fully-defined C12-lipidoids from Supplementary Table S1
     (ESI-MS: molecular formula, calculated m/z, found m/z, charge
     state), plus the two polydisperse branched-PEI lipidoids (C12-bPEI600,
     C12-bPEI1800) which the paper explicitly states have NO defined mass
     by ESI-MS due to polydispersity -- loaded as name-only stub rows
     (molecular_weight=NULL) so the library roster is complete, not
     silently dropped. Also DOPE, Cholesterol, DOTAP, and PEG-DMG (the
     four constant excipients), reusing DOPE/Cholesterol/DOTAP's
     canonical_smiles-keyed rows cross-dataset if already present
     (identical get_or_create_lipid() pattern used throughout this DB).
     molecular_weight for the 16 lipidoids is LOADER-COMPUTED from the
     printed calculated m/z and stated charge state (MW = calc_m/z x
     charge - charge x 1.00728 [proton mass]) -- arithmetic on a printed
     number, not a chart read, but flagged as computed rather than itself
     printed. lipid_code stores the exact printed molecular formula
     (e.g. "C70H145N5O5") as a safe, verifiable anchor. No SMILES are
     given anywhere in the paper for the 16 lipidoids (only hand-drawn
     structures in Fig. 1) or for PEG-DMG, so smiles="" for all of them
     (matching this DB's established convention for SMILES-less lipids,
     e.g. SM-102/ALC-0315 in load_bend_lnp_2025.py).
  2. formulations -- one row per lipidoid, capturing the FOUR CONSTANT
     excipient mol%s explicitly stated in Fig. S3's legend (cholesterol
     46.5%, DOPE 16%, DOTAP 5%, PEG-DMG 2.5% -- identical across every
     formulation in this paper) plus the microfluidic mixing method
     (Methods 2.3, RNP:lipid = 3:1 v/v, 40:1 w/w total-lipid:sgRNA).
     ionizable_mol_pct is set ONLY for the three lipidoids Fig. S10A
     gives an exact table for at their N/P=29 default condition used
     throughout the main screen (C12-200=35%, C12-BAEP=44%, C12-AEP=58%)
     -- left NULL for the other 13, where the equivalent number exists
     only as a bar height in Fig. S3, not a table.
  3. sgrna_sequences -- one row: the exact, fully chemically-modified
     eGFP-targeting sgRNA sequence printed in Methods 2.1 (2'-O-methyl /
     phosphorothioate-modified termini, as stated). Transcribed directly
     from the printed Methods text -- worth an independent check against
     the source PDF before using it experimentally, given how easy a
     single-character transcription slip is in a ~90-nt sequence.
  4. publications / source_datasets -- standard rows.

DELIBERATELY EXCLUDED (chart-only, no printed table anywhere):
  - Fig. 2: crude-lipidoid eGFP knockout % (14 lipidoids x 3 RNP concs).
  - Fig. 3 + S4-S7: purified-lipidoid dose-response knockout curves (11
    lipidoids x 5 concs), hydrodynamic size/PDI, zeta potential,
    encapsulation efficiency, cell viability (MTT).
  - Fig. 4: TNS-assay pH-titration curves.
  - Fig. 5, S8: fluorescence-microscopy uptake/lysosome co-localisation
    (qualitative images, no quantification given as numbers).
  - Fig. 6: galectin-8 spots/cell (endosomal escape).
  - Fig. 7: correlation plots of the above vs. knockout efficiency --
    R^2 values ARE printed exactly (0.03913, 0.0465, 0.5235, 0.9279,
    0.8691) but these are global model-fit statistics, not per-
    formulation measurements, and have no natural formulation_id/
    experiment_id anchor in this schema. Not loaded; mention if you want
    a dataset-level "fit statistics" note added somewhere instead.
  - Fig. 8: 3D spheroid eGFP knockout (C12-200/AEP/BAEP only).
  - Fig. S9: comparison vs. ALC-0315/SM-102 (size, zeta, EE%, knockout).
  - Fig. S10 B-D: size/zeta/EE% for the 3-lipidoid ratio-variant series
    (only panel A, the N/P-ratio table itself, is exact -- loaded above).
  - Fig. S11: mRNA-LNP transfection comparison (a side experiment, not
    Cas9-RNP; also chart-only).

Idempotent: lipids via get_or_create_lipid() (canonical_smiles first,
common_name+source_dataset fallback); formulations/publications/
source_datasets keyed on natural-key columns; sgrna_sequences on sgrna_id
(PK). All writes explicitly gated on --dry-run (nothing relies on
implicit transaction rollback).

Usage:
    python 42_load_lummerstorfer2026_cas9_lipidoids.py /scratch/em3g20/lnp_data/lnp.db --dry-run
    python 42_load_lummerstorfer2026_cas9_lipidoids.py /scratch/em3g20/lnp_data/lnp.db
"""

import argparse
import sqlite3

DATASET_ID = "lummerstorfer2026_cas9_lipidoids"
DOI = "10.1016/j.ejps.2026.107596"
TITLE = ("Lipid nanoparticles for Cas9 ribonucleoprotein delivery: design and "
         "evaluation of ionisable oligoamine-lipidoids")
JOURNAL = "European Journal of Pharmaceutical Sciences"
YEAR = 2026
AUTHORS = "Lummerstorfer M, Xue Z, Zheng D, Konig L, Brunner L, Lachelt U"
URL = "https://doi.org/10.1016/j.ejps.2026.107596"

PROTON_MASS = 1.00728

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
CREATE TABLE IF NOT EXISTS sgrna_sequences (
    sgrna_id          TEXT PRIMARY KEY,
    target_sequence     TEXT NOT NULL,
    pam                   TEXT,
    target_gene             TEXT,
    publication_id            INTEGER REFERENCES publications(publication_id),
    source_dataset               TEXT REFERENCES source_datasets(dataset_id)
);
"""


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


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
        (DATASET_ID, "Lummerstorfer et al. 2026 -- Cas9-RNP oligoamine-lipidoid screen (EJPS)", URL,
         "main.pdf + mmc1.pdf (Supporting Information, user-uploaded)", "PDF",
         "17 ionisable C12-oligoamine-lipidoids (analogue synthesis library derived from C12-200) "
         "screened for Cas9-RNP LNP delivery in HeLa-eGFPtub cells: encapsulation, size/zeta, "
         "eGFP knockout, endosomal escape (galectin-8). In vitro only, no animal work. THIS LOAD "
         "IS SCOPED TO EXACT/PRINTED VALUES ONLY (lipid identity/MS data, constant formulation "
         "mol%s, one N/P-ratio table, the eGFP sgRNA sequence) -- see script docstring; the "
         "paper's main quantitative results (knockout %, EE%, size, zeta, Gal8 spots) are chart-"
         "only and were deliberately NOT loaded, by the user's explicit choice.", None),
    )


def get_or_create_formulation(conn, formulation_id, publication_id, ionizable_id,
                               helper_id, peg_id, sterol_id, fifth_id, ionizable_pct,
                               mixing_method, notes, dry_run=False):
    row = conn.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (formulation_id,)).fetchone()
    if row:
        return
    if dry_run:
        print(f"    [DRY RUN] would insert formulation: {formulation_id}")
        return
    conn.execute(
        """INSERT INTO formulations
           (formulation_id, source_dataset, publication_id, ionizable_lipid_id, helper_lipid_id,
            peg_lipid_id, sterol_lipid_id, fifth_component_lipid_id, ionizable_mol_pct,
            helper_mol_pct, sterol_mol_pct, peg_mol_pct, fifth_component_mol_pct,
            mixing_method, notes)
           VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
        (formulation_id, DATASET_ID, publication_id, ionizable_id, helper_id, peg_id, sterol_id,
         fifth_id, ionizable_pct, 16.0, 46.5, 2.5, 5.0, mixing_method, notes),
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("db_path")
    p.add_argument("--dry-run", action="store_true", help="preview only, no writes")
    args = p.parse_args()
    dr = args.dry_run

    conn = sqlite3.connect(args.db_path)
    conn.executescript(SCHEMA_SQL)

    section("Publications / source_datasets")
    publication_id = get_or_create_publication(conn, dry_run=dr)
    get_or_create_source_dataset(conn, dry_run=dr)
    print(f"  publication_id={publication_id}, source_dataset={DATASET_ID}")

    # ------------------------------------------------------------------
    # Lipids
    # ------------------------------------------------------------------
    section("Lipids -- constant excipients")
    dope_id = get_or_create_lipid(
        conn, DATASET_ID, "DOPE", "helper", lipid_code="4004-05-1",
        smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC", dry_run=dr)
    chol_id = get_or_create_lipid(
        conn, DATASET_ID, "Cholesterol", "sterol", lipid_code="57-88-5",
        smiles="CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C", dry_run=dr)
    dotap_id = get_or_create_lipid(
        conn, DATASET_ID, "DOTAP", "cationic", lipid_code="132172-61-3",
        smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)[N+](C)(C)C", dry_run=dr)
    pegdmg_id = get_or_create_lipid(
        conn, DATASET_ID, "PEG-DMG", "peg", lipid_code=None, smiles=None, molecular_weight=None, dry_run=dr)
    print(f"  DOPE={dope_id}, Cholesterol={chol_id}, DOTAP={dotap_id}, PEG-DMG={pegdmg_id}")

    section("Lipids -- 16 defined lipidoids (Supplementary Table S1, ESI-MS)")
    # (common_name, molecular_formula, calc_mz, found_mz, charge) -- all printed exactly.
    ms_table = [
        ("C12-200",   "C70H145N5O5", 569.0701, 569.0759, 2),
        ("C12-AEP",   "C42H87N3O3",  682.6826, 682.6872, 1),
        ("C12-BAPP",  "C58H120N4O4", 937.9388, 937.9460, 1),
        ("C12-BAPED", "C80H166N4O6", 1280.2886, 1280.2910, 1),
        ("C12-API",   "C30H59N3O2",  494.4686, 494.4735, 1),
        ("C12-DPTA",  "C66H137N3O5", 1053.0637, 1053.0681, 1),
        ("C12-PDBEDA","C79H164N4O6", 633.6404, 633.6423, 2),
        ("C12-TAEA",  "C78H162N4O6", 626.6325, 626.6386, 2),
        ("C12-DETA",  "C64H133N3O5", 1025.0330, 1025.0368, 1),
        ("C12-TETA",  "C78H162N4O6", 1252.2573, 1252.2582, 1),
        ("C12-TEPA",  "C92H191N5O7", 740.2450, 740.2487, 2),
        ("C12-PEHA",  "C106H220N6O8",853.8575, 853.8603, 2),
        ("C12-EDAEP", "C56H116N4O4", 909.9075, 909.9103, 1),
        ("C12-BAEP",  "C56H116N4O4", 909.9075, 909.9103, 1),
        ("C12-DMAEP", "C20H43N3O",   342.3484, 342.3490, 1),
        ("C12-AEMP",  "C31H65N3O2",  512.5155, 512.5168, 1),
    ]
    lipidoid_ids = {}
    for name, formula, calc_mz, found_mz, charge in ms_table:
        mw = round(calc_mz * charge - charge * PROTON_MASS, 4)
        lipidoid_ids[name] = get_or_create_lipid(
            conn, DATASET_ID, name, "ionizable", lipid_code=formula,
            smiles=None, molecular_weight=mw, dry_run=dr)
    print(f"  {len(ms_table)} lipidoids (molecular_weight = loader-computed from printed "
          f"calc. m/z {[n for n,_,_,_,_ in ms_table]} and charge state; lipid_code = printed formula).")

    section("Lipids -- polydisperse branched-PEI lipidoids (no defined mass, stated explicitly)")
    for name in ("C12-bPEI600", "C12-bPEI1800"):
        lipidoid_ids[name] = get_or_create_lipid(
            conn, DATASET_ID, name, "ionizable", lipid_code=None, smiles=None,
            molecular_weight=None, dry_run=dr)
    print("  2 stub rows -- paper states ESI-MS did not resolve these due to polydispersity.")

    # ------------------------------------------------------------------
    # Formulations -- one per lipidoid. Constant mol%s (Fig. S3 legend,
    # printed exactly): cholesterol 46.5%, DOPE 16%, DOTAP 5%, PEG-DMG
    # 2.5%. ionizable_mol_pct set ONLY where Fig. S10A gives an exact
    # table value at the default N/P=29 condition; NULL otherwise (the
    # per-lipidoid ionizable amount for the rest is only a Fig. S3 bar
    # height, not printed).
    # ------------------------------------------------------------------
    section("Formulations")
    MIXING = ("Rapid ethanol/aqueous mixing (equal volumes 5 uM RNP + 5 uM sgRNA -> RNP in HBG, "
              "then ethanolic lipid stock added to aqueous RNP at 3:1 v/v aqueous:ethanol, total "
              "lipid:sgRNA = 40:1 w/w; Methods 2.3, printed exactly).")
    IONIZABLE_PCT_EXACT = {
        # From Fig. S10A's table, the molar-ratio column that yields N/P=29
        # (the default used throughout the main screen) for each lipidoid.
        "C12-200": 35.0,
        "C12-BAEP": 44.0,
        "C12-AEP": 58.0,
    }
    n_ins, n_skip = 0, 0
    for name, lipid_id in lipidoid_ids.items():
        formulation_id = f"Lummerstorfer2026_{name.replace('C12-', 'C12')}"
        ionizable_pct = IONIZABLE_PCT_EXACT.get(name)
        note = ("Constant excipient mol%s (cholesterol 46.5/DOPE 16/DOTAP 5/PEG-DMG 2.5) are "
                "printed exactly (Fig. S3 legend) and apply identically to every formulation in "
                "this paper. ")
        if ionizable_pct is not None:
            note += (f"ionizable_mol_pct={ionizable_pct}% is the exact value from Fig. S10A's "
                      f"table at this lipidoid's default N/P=29 condition (the ratio used "
                      f"throughout the main screen, Figs. 2-8).")
        else:
            note += ("ionizable_mol_pct left NULL: the per-lipidoid amount used to hit N/P=29 "
                      "(varies by nitrogen count, Fig. S3) is only shown as a bar height for this "
                      "lipidoid, not printed as a table value -- not loaded, per chosen scope.")
        if lipid_id is None and not dr:
            continue  # shouldn't happen outside dry-run, but guard anyway
        get_or_create_formulation(
            conn, formulation_id, publication_id, lipid_id, dope_id, pegdmg_id, chol_id, dotap_id,
            ionizable_pct, MIXING, note, dry_run=dr)
        if dr:
            n_ins += 1  # count attempted; get_or_create_formulation prints its own line
    print(f"  {len(lipidoid_ids)} formulations processed "
          f"(ionizable_mol_pct set for {len(IONIZABLE_PCT_EXACT)}: {list(IONIZABLE_PCT_EXACT)}).")

    # ------------------------------------------------------------------
    # sgRNA sequence (Methods 2.1, printed exactly incl. chemical mods)
    # ------------------------------------------------------------------
    section("sgRNA sequence")
    sgrna_id = "Lummerstorfer2026_eGFP"
    seq = ("mG*mA*mC*CAGGAUGGGCACCACCCCGGUGUAACAGCUCCUAUUCCAAAAGUGGCACCGAGUCGGUGC"
           "mU*mU*mU*U")
    target_gene = ("eGFP (full chemically-modified sgRNA as synthesised by IDT: 2'-O-methyl "
                   "RNA nucleosides and phosphorothioate linkages at the first/last 3 "
                   "nucleotides, per Methods 2.1's stated modification key 'm_' / '_*'. "
                   "Transcribed directly from the printed Methods text -- double-check against "
                   "the source PDF before using experimentally, given the sequence's length.")
    if conn.execute("SELECT 1 FROM sgrna_sequences WHERE sgrna_id = ?", (sgrna_id,)).fetchone():
        print("  already present, skipped.")
    elif dr:
        print(f"    [DRY RUN] would insert sgrna_sequences row: {sgrna_id}")
    else:
        conn.execute(
            "INSERT INTO sgrna_sequences (sgrna_id, target_sequence, pam, target_gene, publication_id, source_dataset) "
            "VALUES (?,?,?,?,?,?)",
            (sgrna_id, seq, None, target_gene, publication_id, DATASET_ID),
        )
        print(f"  inserted {sgrna_id}.")

    if dr:
        print("\n[DRY RUN] No changes written.")
    else:
        conn.commit()
        print("\nCommitted.")

    conn.close()


if __name__ == "__main__":
    main()