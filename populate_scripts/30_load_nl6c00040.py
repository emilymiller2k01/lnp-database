#!/usr/bin/env python3
"""
16_load_nl6c00040.py

Populates lnp.db with data from:
Liu, J.; Zhang, Y.; Yao, R.; Ma, T.; Zhao, Z.; Wang, M.
"Mass Spectrometry-Assisted High-Throughput Discovery of Lung-Specific
Lipid Nanoparticles for In Vivo Protein Delivery"
Nano Lett. 2026, 26, 3514-3523. DOI: 10.1021/acs.nanolett.6c00040

Loads:
  - source_datasets / publications
  - lipids (46-member thioketal-acrylate library; named/resolvable members only,
    plus commercial helper lipids used in comparator SORT formulations)
  - formulations (lead BDMPA-TK12 formulation, SAR variants, MC3-SORT comparators)
  - physicochemical_measurements (Table S1 DLS data)
  - experiments (lung enrichment %, functional protein delivery readouts)

Conventions follow existing scripts in /iridisfs/home/em3g20/lnp/:
  get_or_create_lipid_id() with alias-based lookup, ALTER TABLE for missing
  columns, INSERT OR IGNORE for idempotency, safe_float() for numeric parsing,
  --db argparse argument, checkpoint file for resumability.

Usage:
  python 30_load_nl6c00040.py --db /home/em3g20/lnp/lnp.db
"""

import argparse
import json
import os
import sqlite3
import sys

DATASET_ID = "nl6c00040"
CHECKPOINT_SUFFIX = ".checkpoint.json"


def safe_float(x):
    if x is None:
        return None
    try:
        return float(x)
    except (ValueError, TypeError):
        return None


def load_checkpoint(db_path):
    cp_path = db_path + CHECKPOINT_SUFFIX
    if os.path.exists(cp_path):
        with open(cp_path, "r") as f:
            return json.load(f)
    return {}


def save_checkpoint(db_path, cp):
    cp_path = db_path + CHECKPOINT_SUFFIX
    with open(cp_path, "w") as f:
        json.dump(cp, f, indent=2)


def phase_done(cp, phase):
    return cp.get(DATASET_ID, {}).get(phase, False)


def mark_phase_done(cp, phase):
    cp.setdefault(DATASET_ID, {})[phase] = True


def ensure_column(conn, table, column, coltype):
    cur = conn.execute(f"PRAGMA table_info({table})")
    cols = {row[1] for row in cur.fetchall()}
    if column not in cols:
        conn.execute(f"ALTER TABLE {table} ADD COLUMN {column} {coltype}")


def get_or_create_lipid_id(conn, common_name=None, lipid_code=None,
                            lipid_class=None, smiles=None, notes=None):
    """
    Alias-based lookup: try lipid_code first, then common_name.
    Falls back to UNKNOWN:<name> placeholder SMILES since lipids.smiles
    is NOT NULL and most of this library's structures aren't resolvable
    from the figures alone (see nl6c00040 lipid reference doc).
    """
    cur = conn.cursor()
    if lipid_code:
        cur.execute("SELECT lipid_id FROM lipids WHERE lipid_code = ?", (lipid_code,))
        row = cur.fetchone()
        if row:
            return row[0]
    if common_name:
        cur.execute("SELECT lipid_id FROM lipids WHERE common_name = ?", (common_name,))
        row = cur.fetchone()
        if row:
            return row[0]

    placeholder_key = lipid_code or common_name or "UNKNOWN_LIPID"
    fallback_smiles = smiles or f"UNKNOWN:{placeholder_key}"
    canonical = fallback_smiles  # no RDKit canonicalization possible for placeholders

    cur.execute(
        """
        INSERT OR IGNORE INTO lipids
            (smiles, canonical_smiles, lipid_class, common_name, lipid_code, source_dataset)
        VALUES (?, ?, ?, ?, ?, ?)
        """,
        (fallback_smiles, canonical, lipid_class, common_name, lipid_code, DATASET_ID),
    )
    conn.commit()

    cur.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canonical,))
    row = cur.fetchone()
    return row[0] if row else None


def load_source_and_publication(conn, args):
    conn.execute(
        """
        INSERT OR IGNORE INTO source_datasets
            (dataset_id, dataset_name, source_url, local_path, file_format, description, n_records)
        VALUES (?, ?, ?, ?, ?, ?, ?)
        """,
        (
            DATASET_ID,
            "MSHTS Lung-Specific LNP Protein Delivery (Liu et al. 2026)",
            "https://doi.org/10.1021/acs.nanolett.6c00040",
            args.pdf_path or "nl6c00040.pdf",
            "pdf-derived",
            (
                "Barcode-free mass spectrometry-assisted high-throughput screening "
                "(MSHTS) of a 46-member thioketal-acrylate ionizable lipid library "
                "for lung-specific protein delivery. Lead compound BDMPA-TK12. "
                "Includes SAR series, MC3-SORT comparators, and in vivo protein/"
                "mRNA delivery + LPS lung-injury therapeutic data (mouse, beagle dog)."
            ),
            46,
        ),
    )

    conn.execute(
        """
        INSERT OR IGNORE INTO publications
            (doi, title, journal, year, authors, url)
        VALUES (?, ?, ?, ?, ?, ?)
        """,
        (
            "10.1021/acs.nanolett.6c00040",
            "Mass Spectrometry-Assisted High-Throughput Discovery of Lung-Specific "
            "Lipid Nanoparticles for In Vivo Protein Delivery",
            "Nano Letters",
            2026,
            "Liu, J.; Zhang, Y.; Yao, R.; Ma, T.; Zhao, Z.; Wang, M.",
            "https://doi.org/10.1021/acs.nanolett.6c00040",
        ),
    )
    conn.commit()

    cur = conn.execute(
        "SELECT publication_id FROM publications WHERE doi = ?",
        ("10.1021/acs.nanolett.6c00040",),
    )
    return cur.fetchone()[0]


# ---------------------------------------------------------------------
# Lipid library: named/resolvable members of the 46-lipid screen, plus
# commercial helper lipids used in comparator formulations.
# lipid_class: 'ionizable' for the thioketal/O16 series, 'helper'/'peg'/'sterol'
# for the four-component formulation partners.
# ---------------------------------------------------------------------
IONIZABLE_LIPIDS = [
    # lipid_code, notes
    ("4-TK12", "Amine 4 + TK12 acrylate; ionizable + quaternary ammonium; lung-selective MSHTS hit"),
    ("4-TK10", "Amine 4 + TK10 acrylate; lung-selective MSHTS hit"),
    ("7-TK12", "Amine 7 + TK12; ionizable + quaternary ammonium; lung-selective MSHTS hit"),
    ("7-TK10", "Amine 7 + TK10; lung-selective MSHTS hit"),
    ("9-TK12", "= BDMPA-TK12; amine 9 (BDMPA) + TK12; LEAD COMPOUND, ionizable amine + mono-benzyl quaternary ammonium"),
    ("9-TK10", "= BDMPA-TK10; amine 9 (BDMPA) + TK10; lung-selective, shorter tail"),
    ("18-TK12", "Amine 18 + TK12; ionizable + quaternary ammonium; lung-selective MSHTS hit"),
    ("18-TK10", "Amine 18 + TK10; lung-selective MSHTS hit"),
    ("8-TK12", "= DMPA-TK12; amine 8 (DMPA) + TK12; tertiary ionizable amine, NOT benzylated; control, shifts to liver"),
    ("9-TK12-diBn", "= DBDMPA-TK12; amine 9 di-benzylated + TK12; permanently cationic, impaired endosomal escape (SAR)"),
    ("9-O16", "= BDMPA-O16; amine 9 (BDMPA) + O16 (non-ROS-degradable ether acrylate); linker control"),
    ("9-O16B", "= BDMPA-O16B; amine 9 (BDMPA) + O16B (branched ether acrylate); linker control"),
    ("24-TK12", "Amine 24 (aliphatic analog of 9) + TK12; SAR head-amine variant, retains lung specificity"),
    ("25-TK12", "Amine 25 (aliphatic analog of 9) + TK12; SAR head-amine variant"),
    ("26-TK12", "Amine 26 (aliphatic analog of 9) + TK12; SAR head-amine variant"),
    ("9-NO2-TK12", "= 9-TK12-NO2; amine 9 + nitro-phenyl substitution + TK12; SAR ring EWG variant"),
    ("9-Me-TK12", "= 9-TK12-Me; amine 9 + methyl-phenyl substitution + TK12; SAR ring EDG variant"),
]

HELPER_LIPIDS = [
    # lipid_code, common_name, lipid_class
    ("DOPE", "DOPE", "helper"),
    ("CHOL", "Cholesterol", "sterol"),
    ("DMG-PEG2000", "DMG-PEG2000", "peg"),
    ("DLin-MC3-DMA", "DLin-MC3-DMA", "ionizable"),
    ("DSPC", "DSPC", "helper"),
    ("DOTAP", "DOTAP", "cationic"),
]


def load_lipids(conn):
    ids = {}
    for code, notes in IONIZABLE_LIPIDS:
        lid = get_or_create_lipid_id(conn, lipid_code=code, lipid_class="ionizable")
        ids[code] = lid
    for code, common_name, lipid_class in HELPER_LIPIDS:
        lid = get_or_create_lipid_id(conn, lipid_code=code, common_name=common_name, lipid_class=lipid_class)
        ids[code] = lid
    conn.commit()
    return ids


# ---------------------------------------------------------------------
# Formulations
# ---------------------------------------------------------------------
def load_formulations(conn, lipid_ids, pub_id):
    formulations = []

    # Lead formulation: BDMPA-TK12 / DOPE / Chol / DMG-PEG2000, 50:10:38.5:1.5
    formulations.append(dict(
        formulation_id="nl6c00040_BDMPA-TK12_lead",
        ionizable_lipid_id=lipid_ids["9-TK12"],
        helper_lipid_id=lipid_ids["DOPE"],
        sterol_lipid_id=lipid_ids["CHOL"],
        peg_lipid_id=lipid_ids["DMG-PEG2000"],
        ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=38.5, peg_mol_pct=1.5,
        mixing_method="microfluidic",
        notes="Lead lung-targeting formulation; used for BSA-Cy5, beta-Gal, ProTa-Cre, "
              "(-30)GFP-DJ-1, and Fluc mRNA delivery across mouse/beagle dog. Lipid:cargo "
              "protein weight ratio 10:3. Encapsulation efficiency >85% for BSA-Cy5.",
    ))

    # SAR control formulations, same molar ratio, different ionizable lipid
    for code, tag in [("8-TK12", "DMPA-TK12"), ("9-TK12-diBn", "DBDMPA-TK12")]:
        formulations.append(dict(
            formulation_id=f"nl6c00040_{tag}_control",
            ionizable_lipid_id=lipid_ids[code],
            helper_lipid_id=lipid_ids["DOPE"],
            sterol_lipid_id=lipid_ids["CHOL"],
            peg_lipid_id=lipid_ids["DMG-PEG2000"],
            ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=38.5, peg_mol_pct=1.5,
            mixing_method="microfluidic" if tag == "DBDMPA-TK12" else "pipette mixing",
            notes=f"{tag} SAR comparator formulation, same 50:10:38.5:1.5 ratio as lead BDMPA-TK12.",
        ))

    # MC3-based SORT LNP comparators (Figure S1a/c), varying DOTAP molar ratio
    mc3_variants = [
        ("F1", 30), ("F2", 50), ("F3", 100),
    ]
    for tag, dotap_pct in mc3_variants:
        formulations.append(dict(
            formulation_id=f"nl6c00040_MC3-SORT_{tag}",
            ionizable_lipid_id=lipid_ids["DLin-MC3-DMA"],
            helper_lipid_id=lipid_ids["DSPC"],
            sterol_lipid_id=lipid_ids["CHOL"],
            peg_lipid_id=lipid_ids["DMG-PEG2000"],
            fifth_component_lipid_id=lipid_ids["DOTAP"],
            ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=38.5,
            peg_mol_pct=1.5 if tag != "F2" else 2.5,
            fifth_component_mol_pct=dotap_pct,
            mixing_method="microfluidic",
            notes="MC3-based SORT LNP comparator (Fig. S1a,c). DOTAP molar ratio varied "
                  "for lung-tropism tuning; predominantly liver/lung distributed "
                  "(~49% liver / ~28% lung for the representative side-by-side comparator).",
        ))

    for f in formulations:
        cols = ", ".join(f.keys())
        placeholders = ", ".join(["?"] * len(f))
        conn.execute(
            f"INSERT OR IGNORE INTO formulations (source_dataset, publication_id, {cols}) "
            f"VALUES (?, ?, {placeholders})",
            (DATASET_ID, pub_id, *f.values()),
        )
    conn.commit()


# ---------------------------------------------------------------------
# Physicochemical measurements (Table S1)
# ---------------------------------------------------------------------
TABLE_S1 = [
    # formulation_id, size_nm, zeta_mv, batch_label
    ("nl6c00040_DMPA-TK12_control", 130.5, 10.5, "DMPA-TK12/BSA"),
    ("nl6c00040_BDMPA-TK12_lead", 125.3, 21.0, "BDMPA-TK12/BSA"),
    ("nl6c00040_DBDMPA-TK12_control", 124.1, 22.0, "DBDMPA-TK12/BSA"),
    ("nl6c00040_BDMPA-TK12_lead", 186.2, 17.8, "BDMPA-TK12/beta-Gal"),
    ("nl6c00040_BDMPA-TK12_lead", 134.1, 16.3, "BDMPA-TK12/ProTa-Cre"),
    ("nl6c00040_BDMPA-TK12_lead", 153.1, 20.4, "BDMPA-TK12/(-30)GFP-DJ-1"),
]


def load_physicochemical(conn):
    for formulation_id, size_nm, zeta_mv, batch_label in TABLE_S1:
        conn.execute(
            """
            INSERT INTO physicochemical_measurements
                (formulation_id, source_dataset, size_nm, zeta_potential_mv, batch_or_replicate_label)
            VALUES (?, ?, ?, ?, ?)
            """,
            (formulation_id, DATASET_ID, safe_float(size_nm), safe_float(zeta_mv), batch_label),
        )
    conn.commit()


# ---------------------------------------------------------------------
# Experiments: key quantitative in vivo / in vitro readouts
# ---------------------------------------------------------------------
def load_experiments(conn, pub_id):
    experiments = [
        # Lung tissue-distribution enrichment, Fig 2c / S3 quantitative comparison
        dict(formulation_id="nl6c00040_BDMPA-TK12_lead", cargo_type="protein", target_gene=None,
             model_type="BALB/c mice", delivery_target="lung",
             route_of_administration="IV (tail vein)", value_name="pct_total_accumulation_lung",
             value=65.0, notes="BDMPA-TK12/BSA-Cy5 lung accumulation, side-by-side MS comparison vs MC3-SORT (Fig. S3)."),
        dict(formulation_id="nl6c00040_MC3-SORT_F2", cargo_type="protein", target_gene=None,
             model_type="BALB/c mice", delivery_target="lung",
             route_of_administration="IV (tail vein)", value_name="pct_total_accumulation_lung",
             value=28.0, notes="MC3-based SORT LNP lung accumulation (Fig. S3)."),
        dict(formulation_id="nl6c00040_MC3-SORT_F2", cargo_type="protein", target_gene=None,
             model_type="BALB/c mice", delivery_target="liver",
             route_of_administration="IV (tail vein)", value_name="pct_total_accumulation_liver",
             value=49.0, notes="MC3-based SORT LNP liver accumulation (Fig. S3)."),
        # Functional beta-Gal activity, lung vs liver
        dict(formulation_id="nl6c00040_BDMPA-TK12_lead", cargo_type="protein", target_gene=None,
             model_type="BALB/c mice", delivery_target="lung",
             route_of_administration="IV (tail vein)", dose=4, dose_unit="mg/kg",
             value_name="beta-Gal activity fold vs liver", value=9.0,
             notes="Lung beta-Gal activity ~9-fold higher than off-target liver (BDMPA-TK12/beta-Gal-Cy5)."),
        # Gene recombination efficiency (ProTa-Cre, Ai9 mice, endothelial cells)
        dict(formulation_id="nl6c00040_BDMPA-TK12_lead", cargo_type="protein", target_gene="tdTomato (Ai9 loxP-stop)",
             model_type="Ai9 mice", delivery_target="lung_endothelium",
             route_of_administration="IV (tail vein)", dose=1, dose_unit="mg/kg",
             value_name="pct gene recombination efficiency (endothelial)", value=80.0,
             notes="BDMPA-TK12/ProTa-Cre; >80% recombination efficiency in pulmonary vascular endothelial cells (Fig. 5f)."),
        dict(formulation_id="nl6c00040_BDMPA-TK12_lead", cargo_type="protein", target_gene="EGFP (loxP-EGFP)",
             model_type="HeLa-loxP-EGFP cells", delivery_target="in_vitro",
             route_of_administration="in vitro", dose=80, dose_unit="nM protein",
             value_name="pct EGFP-positive cells", value=80.0,
             notes="BDMPA-TK12/ProTa-Cre cellular gene recombination at 80 nM protein (Fig. S14)."),
        # LPS lung inflammation therapeutic model - cytokines
        dict(formulation_id="nl6c00040_BDMPA-TK12_lead", cargo_type="protein", target_gene="DJ-1",
             model_type="BALB/c mice, LPS-induced acute lung injury", delivery_target="lung",
             route_of_administration="IV (tail vein), LPS IP challenge 10 mg/kg", dose=4, dose_unit="mg/kg",
             value_name="BALF IL-6 (pg/mL)", value=55.0,
             notes="BDMPA-TK12/(-30)GFP-DJ-1 pretreatment reduced BALF IL-6 vs LPS-only (~108 pg/mL) (Fig. 6e)."),
        dict(formulation_id="nl6c00040_BDMPA-TK12_lead", cargo_type="protein", target_gene="DJ-1",
             model_type="BALB/c mice, LPS-induced acute lung injury", delivery_target="lung",
             route_of_administration="IV (tail vein), LPS IP challenge 10 mg/kg", dose=4, dose_unit="mg/kg",
             value_name="BALF IL-1beta (pg/mL)", value=130.0,
             notes="BDMPA-TK12/(-30)GFP-DJ-1 pretreatment reduced BALF IL-1beta vs LPS-only (~215 pg/mL) (Fig. 6d)."),
        # Beagle dog cross-species validation
        dict(formulation_id="nl6c00040_BDMPA-TK12_lead", cargo_type="protein", target_gene=None,
             model_type="beagle dog", delivery_target="lung",
             route_of_administration="IV", dose=4, dose_unit="mg/kg beta-Gal-Cy5",
             value_name="qualitative lung specificity", value=None,
             notes="Beagle dog IV BDMPA-TK12/beta-Gal-Cy5: highest fluorescence signal and beta-Gal activity in lung "
                   "among organs at 10 h post-injection, confirming cross-species (mouse->dog) lung specificity (Fig. 4i)."),
    ]

    for e in experiments:
        cols = ", ".join(e.keys())
        placeholders = ", ".join(["?"] * len(e))
        conn.execute(
            f"INSERT INTO experiments (source_dataset, publication_id, {cols}) VALUES (?, ?, {placeholders})",
            (DATASET_ID, pub_id, *e.values()),
        )
    conn.commit()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, help="Path to lnp.db")
    ap.add_argument("--pdf-path", default=None, help="Local path to nl6c00040.pdf (for source_datasets.local_path)")
    args = ap.parse_args()

    if not os.path.exists(args.db):
        print(f"ERROR: db not found at {args.db}", file=sys.stderr)
        sys.exit(1)

    conn = sqlite3.connect(args.db)
    conn.execute("PRAGMA foreign_keys = ON")

    cp = load_checkpoint(args.db)

    if not phase_done(cp, "source_pub"):
        pub_id = load_source_and_publication(conn, args)
        cp.setdefault(DATASET_ID, {})["pub_id"] = pub_id
        mark_phase_done(cp, "source_pub")
        save_checkpoint(args.db, cp)
    else:
        pub_id = cp[DATASET_ID]["pub_id"]

    if not phase_done(cp, "lipids"):
        lipid_ids = load_lipids(conn)
        mark_phase_done(cp, "lipids")
        save_checkpoint(args.db, cp)
    else:
        # re-resolve ids (cheap) for downstream phases
        lipid_ids = load_lipids(conn)

    if not phase_done(cp, "formulations"):
        load_formulations(conn, lipid_ids, pub_id)
        mark_phase_done(cp, "formulations")
        save_checkpoint(args.db, cp)

    if not phase_done(cp, "physicochemical"):
        load_physicochemical(conn)
        mark_phase_done(cp, "physicochemical")
        save_checkpoint(args.db, cp)

    if not phase_done(cp, "experiments"):
        load_experiments(conn, pub_id)
        mark_phase_done(cp, "experiments")
        save_checkpoint(args.db, cp)

    conn.close()
    print(f"Done. Loaded {DATASET_ID} into {args.db}")


if __name__ == "__main__":
    main()