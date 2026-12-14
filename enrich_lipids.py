#!/usr/bin/env python3
"""
enrich_lipids.py

Standardizes lipid SMILES, computes InChIKeys and molecular descriptors,
and writes the results back into the `lipids` table of the LNP SQLite
database. Also re-runs the cross-dataset overlap check using InChIKey
instead of raw canonical_smiles, and prints a summary.

Usage:
    python enrich_lipids.py /scratch/em3g20/lnp_data/lnp.db
    python enrich_lipids.py /scratch/em3g20/lnp_data/lnp.db --dry-run
    python enrich_lipids.py /scratch/em3g20/lnp_data/lnp.db --generate-3d /scratch/em3g20/lnp_data/structures

Requires: rdkit (install with `pip install rdkit` or `conda install -c conda-forge rdkit`)
"""

import argparse
import sqlite3
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from conformer_store import existing_ids

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize
except ImportError:
    sys.exit(
        "RDKit is not installed in this environment.\n"
        "Try: pip install rdkit\n"
        "or:  conda install -c conda-forge rdkit\n"
        "(check `module avail` on your HPC for a pre-built rdkit module first)"
    )

# Silence RDKit's noisy stderr warnings for malformed SMILES; we handle
# and report failures ourselves instead.
RDLogger.DisableLog("rdApp.*")


# ---------------------------------------------------------------------
# Core chemistry functions
# ---------------------------------------------------------------------

_normalizer = rdMolStandardize.Normalizer()
_uncharger = rdMolStandardize.Uncharger()


def standardize_smiles(smiles: str):
    """Parse, normalize, and uncharge a SMILES string. Returns canonical
    SMILES or None if parsing fails."""
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        mol = _normalizer.normalize(mol)
        mol = _uncharger.uncharge(mol)
    except Exception:
        pass  # fall back to the parsed-but-unnormalized mol
    return Chem.MolToSmiles(mol, canonical=True)


def get_inchikey(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        return Chem.MolToInchiKey(mol)
    except Exception:
        return None


def compute_descriptors(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        return {
            "molecular_weight": Descriptors.MolWt(mol),
            "logp": Descriptors.MolLogP(mol),
            "tpsa": Descriptors.TPSA(mol),
            "hbd": rdMolDescriptors.CalcNumHBD(mol),
            "hba": rdMolDescriptors.CalcNumHBA(mol),
            "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
            "n_rings": rdMolDescriptors.CalcNumRings(mol),
            "formal_charge": Chem.GetFormalCharge(mol),
        }
    except Exception:
        return None


def _embed_worker(smiles: str, out_path: str, result_queue):
    """Runs in a separate process so it can be killed if it hangs."""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            result_queue.put(False)
            return
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        params.useRandomCoords = True
        params.maxIterations = 200  # cap embedding attempts instead of default unlimited
        embed_ok = AllChem.EmbedMolecule(mol, params)
        if embed_ok != 0:
            result_queue.put(False)
            return
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        Chem.MolToMolFile(mol, out_path)
        result_queue.put(True)
    except Exception:
        result_queue.put(False)


def generate_3d_structure(smiles: str, out_path: Path, timeout_seconds: int = 30):
    """Embed a 3D conformer and MMFF-optimize it, writing a MOL file.
    Runs in a subprocess with a hard timeout so a single pathological
    molecule (e.g. very large/flexible lipid) can't hang the whole run."""
    import multiprocessing as mp

    ctx = mp.get_context("spawn")
    result_queue = ctx.Queue()
    proc = ctx.Process(target=_embed_worker, args=(smiles, str(out_path), result_queue))
    proc.start()
    proc.join(timeout_seconds)

    if proc.is_alive():
        proc.terminate()
        proc.join()
        return False

    try:
        return result_queue.get_nowait()
    except Exception:
        return False



# ---------------------------------------------------------------------
# Database helpers
# ---------------------------------------------------------------------

def ensure_extra_columns(conn: sqlite3.Connection):
    """Add descriptor columns to `lipids` if they don't already exist.
    SQLite has no IF NOT EXISTS for ALTER TABLE ADD COLUMN, so check
    the schema first."""
    cur = conn.execute("PRAGMA table_info(lipids)")
    existing = {row[1] for row in cur.fetchall()}

    new_columns = {
        "hbd": "INTEGER",
        "hba": "INTEGER",
        "rotatable_bonds": "INTEGER",
        "n_rings": "INTEGER",
        "formal_charge": "INTEGER",
        "standardization_status": "TEXT",  # 'ok', 'parse_failed', 'no_smiles'
    }
    for col, coltype in new_columns.items():
        if col not in existing:
            conn.execute(f"ALTER TABLE lipids ADD COLUMN {col} {coltype}")
    conn.commit()


def fetch_lipids(conn: sqlite3.Connection):
    cur = conn.execute("SELECT lipid_id, smiles, canonical_smiles, inchi_key FROM lipids")
    return cur.fetchall()


def update_lipid(conn: sqlite3.Connection, lipid_id, values: dict):
    cols = ", ".join(f"{k} = ?" for k in values)
    params = list(values.values()) + [lipid_id]
    conn.execute(f"UPDATE lipids SET {cols} WHERE lipid_id = ?", params)


# ---------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------

def process_lipids(conn: sqlite3.Connection, dry_run: bool, generate_3d_dir: Path = None,
                    embed_timeout: int = 30, resume: bool = False):
    rows = fetch_lipids(conn)
    total = len(rows)
    n_ok, n_failed, n_no_smiles = 0, 0, 0

    # Resume support: if generating 3D structures, skip lipids that already
    # have a .mol file on disk from a previous (possibly interrupted) run.
    already_done = set()
    if resume and generate_3d_dir is not None:
        # Loose .mol files AND records in the consolidated SDF store both count
        # as already done; see conformer_store.existing_ids. Looking only at the
        # directory would re-embed every conformer already in the store.
        print("Resume mode: checking which conformers already exist...")
        already_done = existing_ids(loose_dir=generate_3d_dir)
        print(f"Resume mode: found {len(already_done)} existing structures, will skip those lipids' 3D step.")

    print(f"Processing {total} lipids...")

    for i, (lipid_id, smiles, existing_canonical, existing_inchikey) in enumerate(rows, 1):
        if not smiles:
            n_no_smiles += 1
            if not dry_run:
                update_lipid(conn, lipid_id, {"standardization_status": "no_smiles"})
            continue

        canonical = standardize_smiles(smiles)
        if canonical is None:
            n_failed += 1
            if not dry_run:
                update_lipid(conn, lipid_id, {"standardization_status": "parse_failed"})
            continue

        inchikey = get_inchikey(canonical)
        descriptors = compute_descriptors(canonical)

        values = {
            "canonical_smiles": canonical,
            "inchi_key": inchikey,
            "standardization_status": "ok",
        }
        if descriptors:
            values.update({
                "molecular_weight": descriptors["molecular_weight"],
                "logp": descriptors["logp"],
                "tpsa": descriptors["tpsa"],
                "hbd": descriptors["hbd"],
                "hba": descriptors["hba"],
                "rotatable_bonds": descriptors["rotatable_bonds"],
                "n_rings": descriptors["n_rings"],
                "formal_charge": descriptors["formal_charge"],
            })

        if not dry_run:
            try:
                update_lipid(conn, lipid_id, values)
            except sqlite3.IntegrityError:
                # canonical_smiles has a UNIQUE constraint - this lipid
                # duplicates one already standardized. Leave canonical_smiles
                # out and just update the rest.
                values.pop("canonical_smiles", None)
                update_lipid(conn, lipid_id, values)

        if generate_3d_dir is not None and not dry_run and lipid_id not in already_done:
            out_path = generate_3d_dir / f"lipid_{lipid_id}.mol"
            if generate_3d_structure(canonical, out_path, timeout_seconds=embed_timeout):
                conn.execute(
                    """INSERT INTO lipid_structure_files
                       (lipid_id, file_type, local_path, generated_by)
                       VALUES (?, 'mol', ?, 'RDKit_ETKDG')""",
                    (lipid_id, str(out_path)),
                )
            else:
                print(f"  [3D skip] lipid_id={lipid_id} failed or timed out ({embed_timeout}s): {smiles[:80]}")

        n_ok += 1

        if i % 1000 == 0:
            print(f"  {i}/{total} processed ({n_ok} ok, {n_failed} failed, {n_no_smiles} no smiles)")
            if not dry_run:
                conn.commit()

    if not dry_run:
        conn.commit()

    print(f"\nDone. {n_ok} standardized, {n_failed} failed to parse, {n_no_smiles} had no SMILES.")
    return n_ok, n_failed, n_no_smiles


def report_overlap(conn: sqlite3.Connection):
    """Cross-dataset overlap using InChIKey (full and 14-char skeleton)."""
    print("\n--- Cross-dataset overlap (full InChIKey) ---")
    cur = conn.execute("""
        SELECT inchi_key, COUNT(DISTINCT source_dataset) AS n_datasets,
               GROUP_CONCAT(DISTINCT source_dataset) AS datasets
        FROM lipids
        WHERE inchi_key IS NOT NULL AND inchi_key != ''
        GROUP BY inchi_key
        HAVING n_datasets > 1
        ORDER BY n_datasets DESC
    """)
    rows = cur.fetchall()
    print(f"{len(rows)} distinct lipids appear in more than one dataset (full InChIKey match).")
    for r in rows[:20]:
        print(f"  {r[0]}  ->  {r[1]} datasets: {r[2]}")
    if len(rows) > 20:
        print(f"  ... and {len(rows) - 20} more")

    print("\n--- Cross-dataset overlap (skeleton InChIKey, first 14 chars) ---")
    cur = conn.execute("""
        SELECT SUBSTR(inchi_key, 1, 14) AS skeleton, COUNT(DISTINCT source_dataset) AS n_datasets,
               GROUP_CONCAT(DISTINCT source_dataset) AS datasets
        FROM lipids
        WHERE inchi_key IS NOT NULL AND inchi_key != ''
        GROUP BY skeleton
        HAVING n_datasets > 1
        ORDER BY n_datasets DESC
    """)
    rows = cur.fetchall()
    print(f"{len(rows)} distinct lipid skeletons (ignoring stereo/protonation) appear in more than one dataset.")
    for r in rows[:20]:
        print(f"  {r[0]}  ->  {r[1]} datasets: {r[2]}")
    if len(rows) > 20:
        print(f"  ... and {len(rows) - 20} more")

    return rows


def populate_crossref_table(conn: sqlite3.Connection, dry_run: bool):
    """Populate formulation_crossref for formulations whose ionizable
    lipid shares a full InChIKey match across datasets."""
    if dry_run:
        print("\n[dry-run] Skipping formulation_crossref population.")
        return

    conn.execute("""
        INSERT OR IGNORE INTO formulation_crossref
            (formulation_id_a, formulation_id_b, match_confidence, notes)
        SELECT DISTINCT
            fa.formulation_id, fb.formulation_id,
            'exact_smiles_and_ratio',
            'Auto-matched on identical ionizable lipid InChIKey'
        FROM formulations fa
        JOIN lipids la ON fa.ionizable_lipid_id = la.lipid_id
        JOIN lipids lb ON la.inchi_key = lb.inchi_key
        JOIN formulations fb ON fb.ionizable_lipid_id = lb.lipid_id
        WHERE fa.formulation_id < fb.formulation_id
          AND fa.source_dataset != fb.source_dataset
          AND la.inchi_key IS NOT NULL AND la.inchi_key != ''
    """)
    conn.commit()

    n = conn.execute("SELECT COUNT(*) FROM formulation_crossref").fetchone()[0]
    print(f"\nformulation_crossref table now has {n} rows.")


def main():
    parser = argparse.ArgumentParser(description="Standardize LNP lipids and compute descriptors.")
    parser.add_argument("db_path", type=str, help="Path to the SQLite database, e.g. /scratch/em3g20/lnp_data/lnp.db")
    parser.add_argument("--dry-run", action="store_true", help="Compute and report only; do not write to the database.")
    parser.add_argument("--generate-3d", type=str, default=None,
                         help="Directory to write 3D .mol structure files for each lipid. Skipped if not provided.")
    parser.add_argument("--skip-crossref", action="store_true",
                         help="Do not populate the formulation_crossref table.")
    parser.add_argument("--embed-timeout", type=int, default=30,
                         help="Max seconds allowed per molecule for 3D embedding before it is skipped (default: 30).")
    parser.add_argument("--resume", action="store_true",
                         help="Skip 3D generation for lipids that already have a .mol file in --generate-3d dir.")
    args = parser.parse_args()

    db_path = Path(args.db_path)
    if not db_path.exists():
        sys.exit(f"Database not found at {db_path}")

    generate_3d_dir = None
    if args.generate_3d:
        generate_3d_dir = Path(args.generate_3d)
        generate_3d_dir.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA foreign_keys = ON")

    if not args.dry_run:
        ensure_extra_columns(conn)

    process_lipids(conn, dry_run=args.dry_run, generate_3d_dir=generate_3d_dir,
                    embed_timeout=args.embed_timeout, resume=args.resume)
    report_overlap(conn)

    if not args.skip_crossref:
        populate_crossref_table(conn, dry_run=args.dry_run)

    conn.close()
    print("\nAll done.")


if __name__ == "__main__":
    main()