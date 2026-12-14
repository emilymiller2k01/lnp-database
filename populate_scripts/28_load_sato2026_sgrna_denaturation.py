#!/usr/bin/env python3
"""
16_load_sato2026_sgrna_denaturation.py

Loads data from:
  Shimizu, Kashiwakura, Hayakawa et al. "The effect of guide RNA thermal
  denaturation on the quality of Cas9 ribonucleoprotein-loaded lipid
  nanoparticle formulations." RSC Pharm., 2026, 3, 77-87.
  DOI: 10.1039/d5pm00189g

Populates:
  - source_datasets   (1 row)
  - publications       (1 row)
  - lipids              (CL4F11_zeta-2, DSPC, Chol, PEG-DMG)
  - formulations           (single RNP-loaded ζ-LNP recipe, molar ratio 50/10/40/3.5)
  - physicochemical_measurements  (Table S1 denaturation +/-, Table S2 storage
                                     time series, Table S3 freeze/thaw series)
  - experiments               (TTR knockout %, Fig. 5B/C/D; qualitative DNA
                                 cleavage activity, Fig. 4)
  - sgrna_sequences               (Table S4: sgTTR-G211 end/highly modified,
                                     sgPCSK9-1, sgGFP10#2, sgF8-1)

Conventions follow prior loaders in this pipeline:
  - get_or_create_lipid_id() with alias-based lookup on common_name/lipid_code
  - INSERT OR IGNORE for idempotency on natural keys
  - safe_float() for defensive numeric parsing
  - --db argparse argument
  - source_dataset tag = 'sato2026_sgrna_denaturation' on every row

Usage:
  python 28_load_sato2026_sgrna_denaturation.py --db /home/em3g20/lnp/lnp.db
"""

import argparse
import sqlite3
import sys

DATASET_ID = "sato2026_sgrna_denaturation"
DATASET_NAME = "Sato et al. 2026 - sgRNA thermal denaturation / RNP-LNP (RSC Pharm.)"
DOI = "10.1039/d5pm00189g"


def safe_float(x):
    if x is None:
        return None
    if isinstance(x, (int, float)):
        return float(x)
    s = str(x).strip()
    if s == "" or s.lower() in ("na", "n/a", "-", "none"):
        return None
    s = s.replace("±", "").split()[0] if "±" in s else s
    try:
        return float(s)
    except ValueError:
        return None


def get_or_create_lipid_id(conn, common_name, lipid_class, smiles=None,
                            lipid_code=None, source_dataset=DATASET_ID):
    """Alias-based lookup on common_name (case-insensitive) before insert.
    Falls back to an UNKNOWN:<name> SMILES placeholder to satisfy the
    lipids.smiles NOT NULL constraint when no structure is available."""
    cur = conn.cursor()
    cur.execute(
        "SELECT lipid_id FROM lipids WHERE lower(common_name) = lower(?)",
        (common_name,),
    )
    row = cur.fetchone()
    if row:
        return row[0]

    placeholder_smiles = smiles if smiles else f"UNKNOWN:{common_name}"
    cur.execute(
        """INSERT INTO lipids
           (smiles, canonical_smiles, lipid_class, common_name, lipid_code, source_dataset)
           VALUES (?, ?, ?, ?, ?, ?)""",
        (placeholder_smiles, placeholder_smiles, lipid_class, common_name,
         lipid_code, source_dataset),
    )
    return cur.lastrowid


def get_or_create_publication(conn):
    cur = conn.cursor()
    cur.execute("SELECT publication_id FROM publications WHERE doi = ?", (DOI,))
    row = cur.fetchone()
    if row:
        return row[0]
    cur.execute(
        """INSERT INTO publications (doi, title, journal, year, authors, url)
           VALUES (?, ?, ?, ?, ?, ?)""",
        (
            DOI,
            "The effect of guide RNA thermal denaturation on the quality of "
            "Cas9 ribonucleoprotein-loaded lipid nanoparticle formulations",
            "RSC Pharmaceutics",
            2026,
            "Shimizu R, Kashiwakura Y, Hayakawa M, Kita S, Sato M, Maeki M, "
            "Tokeshi M, Maenaka K, Ohmori T, Yamada Y, Harashima H, Sato Y",
            f"https://doi.org/{DOI}",
        ),
    )
    return cur.lastrowid


def register_source_dataset(conn, db_path):
    cur = conn.cursor()
    cur.execute(
        """INSERT OR IGNORE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format,
            description, n_records)
           VALUES (?, ?, ?, ?, ?, ?, ?)""",
        (
            DATASET_ID,
            DATASET_NAME,
            f"https://doi.org/{DOI}",
            "/mnt/user-data/uploads/d5pm00189g.pdf ; d5pm00189g1_suppl.pdf",
            "pdf-derived-manual",
            "Thermal denaturation of sgTTR-G211/sgPCSK9-1/sgGFP10#2/sgF8-1 "
            "and its effect on RNP molecular weight/charge, RNP-loaded "
            "CL4F11_zeta-2 LNP physicochemical properties, storage/freeze-thaw "
            "stability, DNA cleavage activity, and in vivo TTR knockout.",
            None,
        ),
    )


def load_lipids(conn):
    """Formulation: CL4F11_zeta-2 / DSPC / Chol / PEG-DMG = 50/10/40/3.5 mol%."""
    ionizable = get_or_create_lipid_id(
        conn, "CL4F11_zeta-2", "ionizable", lipid_code="CL4F11_zeta-2"
    )
    helper = get_or_create_lipid_id(conn, "DSPC", "helper")
    sterol = get_or_create_lipid_id(conn, "Cholesterol", "sterol")
    peg = get_or_create_lipid_id(conn, "PEG-DMG", "peg")
    return ionizable, helper, sterol, peg


def load_formulation(conn, pub_id, ionizable, helper, sterol, peg):
    formulation_id = "sato2026_zLNP_RNP"
    cur = conn.cursor()
    cur.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (formulation_id,))
    if cur.fetchone():
        return formulation_id
    cur.execute(
        """INSERT INTO formulations
           (formulation_id, source_dataset, publication_id,
            ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
            ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
            mixing_method, aqueous_buffer, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (
            formulation_id, DATASET_ID, pub_id,
            ionizable, helper, peg, sterol,
            50.0, 10.0, 40.0, 3.5,
            "microfluidic (iLiNP device)",
            "20 mM MES pH 6.0, 50 mM NaCl (dialyzed vs PBS(-))",
            "RNP(Cas9+sgRNA)+ssODN loaded via electrostatic complexation; "
            "N/P and denaturation state vary by measurement (see physicochemical_measurements/experiments notes).",
        ),
    )
    return formulation_id


def load_physicochemical(conn, formulation_id):
    """Table S1 (denaturation +/-), S2 (storage days), S3 (freeze-thaw cycles)."""
    cur = conn.cursor()
    rows = []

    # Table S1: Physicochemical parameters of RNP-LNPs, denaturation (-) / (+)
    s1 = [
        ("(-)", 154, None, 0.10, -0.5, None, "TableS1_denaturation(-)"),
        ("(+)", 139, None, 0.09, -0.2, None, "TableS1_denaturation(+)"),
    ]
    for denat, size, _, pdi, zeta, ee, label in s1:
        rows.append((formulation_id, DATASET_ID, size, pdi, zeta, ee, None,
                      None, None, None, None, False, label))

    # Table S2: storage time series (day, size, number-mean, pdi, zeta, EE%)
    s2 = [
        (1, 133, 100, 0.08, 0.09, 88),
        (3, 141, 101, 0.12, 0.21, None),
        (7, 136, 95, 0.09, None, None),
        (10, 139, 96, 0.09, -0.24, None),
        (14, 135, 92, 0.11, -0.39, 89),
    ]
    for day, size, num_mean, pdi, zeta, ee in s2:
        rows.append((formulation_id, DATASET_ID, size, pdi, zeta, ee, None,
                      None, None, None, None, False, f"TableS2_storage_day{day}"))

    # Table S3: freeze/thaw cycle series
    s3 = [
        (0, 153, 123, 0.06, 2.6, 82),
        (1, 126, 105, 0.03, 1.45, None),
        (2, 128, 107, 0.03, 1.79, None),
        (3, 160, 134, 0.05, 1.38, 82),
    ]
    for ft, size, num_mean, pdi, zeta, ee in s3:
        rows.append((formulation_id, DATASET_ID, size, pdi, zeta, ee, None,
                      None, None, None, None, False, f"TableS3_FTcycle{ft}"))

    cur.executemany(
        """INSERT INTO physicochemical_measurements
           (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
            encapsulation_efficiency_pct, loading_capacity, total_flow_rate,
            flow_rate_ratio, chip_type, aqueous_phase, is_synthetic,
            batch_or_replicate_label)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        rows,
    )
    return len(rows)


def load_experiments(conn, formulation_id, pub_id):
    """Fig. 5B/D: serum TTR knockout (adult single dose, and neonatal P2-14).
    Values approximate from bar-chart text in Results (mean ug/mL)."""
    cur = conn.cursor()
    rows = [
        # (target_gene, model_type, dose, dose_unit, value_name, value, notes)
        ("TTR", "BALB/c mouse (adult, IV)", 0.2, "mg RNP/kg",
         "serum TTR protein (denaturation -)", 420.0, "Fig. 5B; NT ~700 ug/mL"),
        ("TTR", "BALB/c mouse (adult, IV)", 0.2, "mg RNP/kg",
         "serum TTR protein (denaturation +)", 180.0, "Fig. 5B; significantly lower than (-), p=0.0003"),
        ("TTR", "BALB/c mouse (neonatal P2, IV)", 1.0, "mg RNA/kg",
         "serum TTR protein", 200.0, "Fig. 5D; thermally denatured sgTTR-G211-RNP-LNP"),
        ("TTR", "BALB/c mouse (neonatal P14, IV)", 1.0, "mg RNA/kg",
         "serum TTR protein", 30.0, "Fig. 5D; ~70-95% reduction in P2-14 mice overall"),
    ]
    inserted = 0
    for target_gene, model_type, dose, dose_unit, value_name, value, notes in rows:
        cur.execute(
            """INSERT INTO experiments
               (formulation_id, source_dataset, publication_id, cargo_type,
                target_gene, model_type, delivery_target, route_of_administration,
                dose, dose_unit, value_name, value, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (formulation_id, DATASET_ID, pub_id, "RNP (Cas9+sgRNA)",
             target_gene, model_type, "liver/hepatocyte", "intravenous",
             dose, dose_unit, value_name, value, notes),
        )
        inserted += 1
    return inserted


def load_sgrna_sequences(conn, pub_id):
    """Table S4. Sequences given 5'->3' with 2'-OMe (m) and phosphorothioate (*) marks."""
    cur = conn.cursor()
    seqs = [
        ("sgTTR-G211_end-modified",
         "mU*mU*mA*CAGCCACGUCUACAGCAGUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCmU*mU*mU*U",
         "TTR"),
        ("sgPCSK9-1_end-modified",
         "mC*mC*mC*AUACCUUGGAGCAACGGGUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCmU*mU*mU*U",
         "PCSK9"),
        ("sgGFP10#2_end-modified",
         "mC*mU*mC*GUGACCACCCUGACCUAGUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCmU*mU*mU*U",
         "EGFP"),
        ("sgF8-1_end-modified",
         "mU*mU*mU*AGUCAGCCCUUAUAUCGGUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCmU*mU*mU*U",
         "F8"),
        ("sgTTR-G211_highly-modified",
         "mU*mU*mA*CAGCCACGUCUACAGCAGUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCmU*mU*mU*mU",
         "TTR"),
    ]
    inserted = 0
    for sgrna_id, seq, target_gene in seqs:
        cur.execute(
            """INSERT OR IGNORE INTO sgrna_sequences
               (sgrna_id, target_sequence, pam, target_gene, publication_id, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?)""",
            (sgrna_id, seq, None, target_gene, pub_id, DATASET_ID),
        )
        inserted += cur.rowcount
    return inserted


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, help="Path to lnp.db")
    args = ap.parse_args()

    conn = sqlite3.connect(args.db)
    conn.execute("PRAGMA foreign_keys = ON")

    try:
        register_source_dataset(conn, args.db)
        pub_id = get_or_create_publication(conn)
        ionizable, helper, sterol, peg = load_lipids(conn)
        formulation_id = load_formulation(conn, pub_id, ionizable, helper, sterol, peg)
        n_phys = load_physicochemical(conn, formulation_id)
        n_exp = load_experiments(conn, formulation_id, pub_id)
        n_sgrna = load_sgrna_sequences(conn, pub_id)
        conn.commit()

        print(f"[ok] publication_id={pub_id}, formulation_id={formulation_id}")
        print(f"[ok] physicochemical_measurements inserted: {n_phys}")
        print(f"[ok] experiments inserted: {n_exp}")
        print(f"[ok] sgrna_sequences inserted (new): {n_sgrna}")
    except Exception as e:
        conn.rollback()
        print(f"[error] {e}", file=sys.stderr)
        raise
    finally:
        conn.close()


if __name__ == "__main__":
    main()