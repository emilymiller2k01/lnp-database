#!/usr/bin/env python3
"""
Load the LNP Atlas dataset (lnp_atlas.csv) into the unified LNP SQLite schema.

Usage:
    python3 load_lnp_atlas.py \
        --db /scratch/em3g20/lnp_data/lnp.db \
        --csv /home/em3g20/lnp/data/lnp_atlas.csv

Assumes the schema in your unified_lnp_schema.sql has already been applied
to the target DB, e.g.:
    sqlite3 /scratch/em3g20/lnp_data/lnp.db < unified_lnp_schema.sql
"""

import argparse
import csv
import sqlite3
import sys
from pathlib import Path

try:
    from rdkit import Chem
    HAVE_RDKIT = True
except ImportError:
    HAVE_RDKIT = False
    print("[warn] rdkit not installed - falling back to raw SMILES strings "
          "for dedup instead of canonical SMILES/InChIKey. "
          "For reliable cross-dataset lipid matching, install rdkit "
          "(pip install rdkit) and re-run.", file=sys.stderr)

DATASET_ID = "lnp_atlas"
DATASET_NAME = "LNP Atlas"
DATASET_URL = "https://lnp-atlas.kisti.re.kr/"


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

def canon_smiles(smiles):
    """Return (canonical_smiles, inchi_key) using RDKit if available,
    else (raw_smiles, None)."""
    smiles = (smiles or "").strip()
    if not smiles:
        return None, None
    if not HAVE_RDKIT:
        return smiles, None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles, None
    canon = Chem.MolToSmiles(mol)
    try:
        inchi_key = Chem.MolToInchiKey(mol)
    except Exception:
        inchi_key = None
    return canon, inchi_key


def detect_encoding(csv_path):
    """Try utf-8 first; fall back to cp1252 (common for Excel-exported
    CSVs with degree signs, micro signs, etc.), then latin-1 which never
    fails to decode."""
    raw = csv_path.read_bytes()
    for enc in ("utf-8", "cp1252"):
        try:
            raw.decode(enc)
            return enc
        except UnicodeDecodeError:
            continue
    return "latin-1"


def parse_float(val):
    if val is None:
        return None
    val = val.strip()
    if val == "":
        return None
    try:
        return float(val)
    except ValueError:
        return None


def parse_molar_ratio(ratio_str):
    """
    LNP Atlas encodes ratios as 'ionizable:peg:sterol:helper', e.g.
    '50:1.5:38.5:10'. Returns a dict of 4 floats or None if unparsable.
    """
    if not ratio_str:
        return None
    parts = [p.strip() for p in ratio_str.split(":")]
    if len(parts) != 4:
        return None
    try:
        ionizable, peg, sterol, helper = (float(p) for p in parts)
    except ValueError:
        return None
    return {
        "ionizable_mol_pct": ionizable,
        "peg_mol_pct": peg,
        "sterol_mol_pct": sterol,
        "helper_mol_pct": helper,
    }


def get_or_create_lipid(cur, smiles, lipid_class, common_name, source_dataset):
    """Dedup lipids by canonical_smiles. Returns lipid_id, or None if no SMILES."""
    smiles = (smiles or "").strip()
    if not smiles:
        return None

    canon, inchi_key = canon_smiles(smiles)
    if canon is None:
        return None

    cur.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,))
    row = cur.fetchone()
    if row:
        return row[0]

    cur.execute(
        """
        INSERT INTO lipids (
            smiles, canonical_smiles, inchi_key, lipid_class,
            common_name, source_dataset
        ) VALUES (?, ?, ?, ?, ?, ?)
        """,
        (smiles, canon, inchi_key, lipid_class, common_name, source_dataset),
    )
    return cur.lastrowid


def get_or_create_publication(cur, title, authors, doi, journal, year):
    doi = (doi or "").strip() or None
    title = (title or "").strip() or None
    if not doi and not title:
        return None

    if doi:
        cur.execute("SELECT publication_id FROM publications WHERE doi = ?", (doi,))
        row = cur.fetchone()
        if row:
            return row[0]

    year_int = None
    if year:
        try:
            year_int = int(float(year))
        except ValueError:
            year_int = None

    cur.execute(
        """
        INSERT INTO publications (doi, title, journal, year, authors)
        VALUES (?, ?, ?, ?, ?)
        """,
        (doi, title, journal, year_int, authors),
    )
    return cur.lastrowid


# ---------------------------------------------------------------------
# Main load
# ---------------------------------------------------------------------

def register_source_dataset(cur, csv_path, n_records):
    cur.execute(
        """
        INSERT INTO source_datasets (
            dataset_id, dataset_name, source_url, local_path,
            file_format, description, n_records
        ) VALUES (?, ?, ?, ?, ?, ?, ?)
        ON CONFLICT(dataset_id) DO UPDATE SET
            n_records = excluded.n_records,
            local_path = excluded.local_path
        """,
        (
            DATASET_ID,
            DATASET_NAME,
            DATASET_URL,
            str(csv_path),
            "csv",
            "LNP Atlas: curated LNP formulations with lipid SMILES, "
            "physicochemical characterization, and bioactivity metadata.",
            n_records,
        ),
    )


def load_row(cur, row, row_num):
    lnp_id = (row.get("lnp_id") or "").strip()
    if not lnp_id:
        print(f"[skip] row {row_num}: missing lnp_id", file=sys.stderr)
        return
    formulation_id = f"lnp_atlas_{lnp_id}"

    # --- publication -------------------------------------------------
    pub_id = get_or_create_publication(
        cur,
        title=row.get("paper_title"),
        authors=row.get("paper_authors"),
        doi=row.get("paper_doi"),
        journal=row.get("paper_journal"),
        year=row.get("paper_year"),
    )

    # --- lipids --------------------------------------------------------
    ionizable_id = get_or_create_lipid(
        cur, row.get("ionizable_lipid_smiles"), "ionizable",
        row.get("ionizable_lipid_original") or row.get("ionizable_lipid"),
        DATASET_ID,
    )
    peg_id = get_or_create_lipid(
        cur, row.get("peg_lipid_smiles"), "peg",
        row.get("peg_lipid_original") or row.get("peg_lipid"),
        DATASET_ID,
    )
    sterol_id = get_or_create_lipid(
        cur, row.get("sterol_lipid_smiles"), "sterol",
        row.get("sterol_lipid_original") or row.get("sterol_lipid"),
        DATASET_ID,
    )
    helper_id = get_or_create_lipid(
        cur, row.get("helper_lipid_smiles"), "helper",
        row.get("helper_lipid_original") or row.get("helper_lipid"),
        DATASET_ID,
    )

    # --- molar ratio ("50:1.5:38.5:10" -> ionizable:peg:sterol:helper) -
    ratios = parse_molar_ratio(row.get("lipid_molar_ratio")) or {}

    # --- synthesis_info: semi-structured "key: val; key: val" string ---
    synth_info = row.get("synthesis_info") or ""
    synth_fields = {}
    for chunk in synth_info.split(";"):
        if ":" in chunk:
            k, _, v = chunk.partition(":")
            synth_fields[k.strip()] = v.strip()

    mixing_method = synth_fields.get("synthesis_method")
    aqueous_buffer = synth_fields.get("aqueous_phase_composition")

    notes_parts = []
    if row.get("target_type"):
        notes_parts.append(f"target_type={row['target_type']}")
    if row.get("nucleic_acid_sequence"):
        notes_parts.append(f"nucleic_acid_sequence={row['nucleic_acid_sequence']}")
    notes = "; ".join(notes_parts) or None

    cur.execute(
        """
        INSERT INTO formulations (
            formulation_id, source_dataset, publication_id,
            ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
            ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
            mixing_method, aqueous_buffer, notes
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        ON CONFLICT(formulation_id) DO NOTHING
        """,
        (
            formulation_id, DATASET_ID, pub_id,
            ionizable_id, helper_id, peg_id, sterol_id,
            ratios.get("ionizable_mol_pct"), ratios.get("helper_mol_pct"),
            ratios.get("sterol_mol_pct"), ratios.get("peg_mol_pct"),
            mixing_method, aqueous_buffer, notes,
        ),
    )

    # --- physicochemical measurement -----------------------------------
    cur.execute(
        """
        INSERT INTO physicochemical_measurements (
            formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
            encapsulation_efficiency_pct
        ) VALUES (?, ?, ?, ?, ?, ?)
        """,
        (
            formulation_id, DATASET_ID,
            parse_float(row.get("particle_size_nm_std")),
            parse_float(row.get("pdi_std")),
            parse_float(row.get("zeta_potential_mv_std")),
            parse_float(row.get("encapsulation_efficiency_percent_std")),
        ),
    )

    # --- bioactivity experiment (from free-text bioactivity_profile) ---
    bioact = row.get("bioactivity_profile") or ""
    bio_fields = {}
    for chunk in bioact.split(";"):
        if ":" in chunk:
            k, _, v = chunk.partition(":")
            bio_fields[k.strip()] = v.strip()

    if bio_fields:
        cur.execute(
            """
            INSERT INTO experiments (
                formulation_id, source_dataset, publication_id,
                cargo_type, model_type, delivery_target,
                route_of_administration, dose, notes
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                formulation_id, DATASET_ID, pub_id,
                row.get("target_type"),
                bio_fields.get("animal_model"),
                bio_fields.get("biodistribution_result"),
                bio_fields.get("administration_route"),
                parse_float(bio_fields.get("dose")),
                bioact,
            ),
        )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, help="Path to lnp.db (SQLite)")
    ap.add_argument("--csv", required=True, help="Path to lnp_atlas.csv")
    args = ap.parse_args()

    db_path = Path(args.db)
    csv_path = Path(args.csv)

    if not csv_path.exists():
        sys.exit(f"CSV not found: {csv_path}")
    if not db_path.exists():
        sys.exit(
            f"DB not found: {db_path}\n"
            f"Create it first by applying your schema, e.g.:\n"
            f"  sqlite3 {db_path} < unified_lnp_schema.sql"
        )

    encoding = detect_encoding(csv_path)
    print(f"[info] reading CSV as {encoding}")
    with open(csv_path, newline="", encoding=encoding, errors="replace") as f:
        rows = list(csv.DictReader(f))

    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA foreign_keys = ON")
    cur = conn.cursor()

    try:
        register_source_dataset(cur, csv_path, len(rows))
        for i, row in enumerate(rows, start=1):
            load_row(cur, row, i)
        conn.commit()
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()

    print(f"Loaded {len(rows)} LNP Atlas rows into {db_path}")


if __name__ == "__main__":
    main()