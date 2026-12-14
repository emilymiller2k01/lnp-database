#!/usr/bin/env python3
"""
16_load_nanornp_cas9_paper.py

Populates lnp.db with data from:
  Lee, Kang, Oh et al. "Nano-assembly of a Chemically Tailored Cas9
  Ribonucleoprotein for In Vivo Gene Editing and Cancer Immunotherapy"
  Chem. Mater. 2022, 34, 547-561. DOI: 10.1021/acs.chemmater.1c02844

This paper's primary system (NanoRNP: Cas9-polymer conjugate + sgRNA +
phosphorothioate ssDNA) is NOT a lipid nanoparticle -- it's a polymer/DNA
condensate, so it is not loaded as an LNP `formulation`. The one LNP
formulation in the paper is the conventional DLin-MC3-DMA lipid nanoparticle
used in Table S3 as a benchmark/control for delivering unmodified Cas9 RNP
in vivo. This script loads:

  1. source_datasets entry
  2. publications entry
  3. lipids: DLin-MC3-DMA, DSPC, cholesterol, DMG-PEG (dedup by common_name)
  4. formulations: the one DLin-MC3-DMA LNP formulation (weight ratios from
     Table S3 legend)
  5. experiments: in vivo tumor indel-frequency results for that LNP
     formulation at two doses (Table S3)
  6. sgrna_sequences: sg-1, sg-2, sg-3, scr (Table S1)
  7. pcr_primers: PD-L1 target DNA primers and NGS primers (Table S1)

Conventions follow prior scripts in this series: get_or_create_lipid_id()
with common_name-based lookup, safe_float() for numeric parsing,
INSERT OR IGNORE for idempotency, --db argparse argument.
"""

import argparse
import sqlite3
import sys


DATASET_ID = "lee2022_nanornp_cas9"


def safe_float(val):
    if val is None:
        return None
    try:
        return float(str(val).strip())
    except (ValueError, TypeError):
        return None


def get_or_create_lipid_id(cur, common_name, lipid_class, smiles=None, source_dataset=None):
    """Look up a lipid by common_name (case-insensitive); create if absent.
    Uses a placeholder SMILES per the UNKNOWN:<name> convention when no
    structure is given, to satisfy the NOT NULL / UNIQUE(canonical_smiles)
    constraints without colliding with real entries.
    """
    cur.execute(
        "SELECT lipid_id FROM lipids WHERE common_name = ? COLLATE NOCASE",
        (common_name,),
    )
    row = cur.fetchone()
    if row:
        return row[0]

    if smiles is None:
        smiles = f"UNKNOWN:{common_name}"

    cur.execute(
        """
        INSERT OR IGNORE INTO lipids
            (smiles, canonical_smiles, lipid_class, common_name, source_dataset)
        VALUES (?, ?, ?, ?, ?)
        """,
        (smiles, smiles, lipid_class, common_name, source_dataset),
    )
    cur.execute(
        "SELECT lipid_id FROM lipids WHERE common_name = ? COLLATE NOCASE",
        (common_name,),
    )
    return cur.fetchone()[0]


def register_source_dataset(cur, local_path):
    cur.execute(
        """
        INSERT OR IGNORE INTO source_datasets
            (dataset_id, dataset_name, source_url, local_path, file_format, description)
        VALUES (?, ?, ?, ?, ?, ?)
        """,
        (
            DATASET_ID,
            "Lee et al. 2022 NanoRNP Cas9 (Chem. Mater.)",
            "https://doi.org/10.1021/acs.chemmater.1c02844",
            local_path,
            "pdf-derived",
            (
                "Cas9-polymer/DNA NanoRNP paper; used here only for its one "
                "conventional DLin-MC3-DMA LNP benchmark formulation (Table S3), "
                "plus sgRNA sequences and PCR primers (Table S1)."
            ),
        ),
    )


def register_publication(cur):
    cur.execute(
        "SELECT publication_id FROM publications WHERE doi = ?",
        ("10.1021/acs.chemmater.1c02844",),
    )
    row = cur.fetchone()
    if row:
        return row[0]

    cur.execute(
        """
        INSERT INTO publications (doi, title, journal, year, authors, url)
        VALUES (?, ?, ?, ?, ?, ?)
        """,
        (
            "10.1021/acs.chemmater.1c02844",
            "Nano-assembly of a Chemically Tailored Cas9 Ribonucleoprotein "
            "for In Vivo Gene Editing and Cancer Immunotherapy",
            "Chem. Mater.",
            2022,
            "Lee J, Kang YK, Oh E, Jeong J, Im SH, Kim DK, Lee H, Kim SG, "
            "Jung K, Chung HJ",
            "https://doi.org/10.1021/acs.chemmater.1c02844",
        ),
    )
    return cur.lastrowid


def load_formulation_and_experiments(cur, publication_id):
    ionizable_id = get_or_create_lipid_id(cur, "DLin-MC3-DMA", "ionizable", source_dataset=DATASET_ID)
    helper_id = get_or_create_lipid_id(cur, "DSPC", "helper", source_dataset=DATASET_ID)
    sterol_id = get_or_create_lipid_id(cur, "Cholesterol", "sterol", source_dataset=DATASET_ID)
    peg_id = get_or_create_lipid_id(cur, "DMG-PEG", "peg", source_dataset=DATASET_ID)

    formulation_id = "lee2022_MC3_LNP_CasRNP"

    cur.execute(
        """
        INSERT OR IGNORE INTO formulations
            (formulation_id, source_dataset, publication_id,
             ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
             ionizable_mass_ratio, phospholipid_mass_ratio,
             cholesterol_mass_ratio, peg_mass_ratio,
             notes)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """,
        (
            formulation_id,
            DATASET_ID,
            publication_id,
            ionizable_id,
            helper_id,
            peg_id,
            sterol_id,
            safe_float(50),
            safe_float(10),
            safe_float(38.5),
            safe_float(1.5),
            (
                "Conventional LNP benchmark for unmodified Cas9 RNP delivery "
                "(Table S3). Weight ratio DLin-MC3-DMA:DSPC:cholesterol:DMG-PEG "
                "= 50:10:38.5:1.5; weight ratio Cas9 RNP:lipid = 1:25."
            ),
        ),
    )

    # Table S3: in vivo tumor indel frequencies, B16 melanoma, 26 days post-treatment
    table_s3_rows = [
        # (dose_ug, dose_label, n_tumors, n_tumors_pos, n_samples, n_samples_pos, pct_indel)
        (None, "PBS control", 2, 0, 3, 0, 0.0),
        (25, "LNP (25 ug)", 4, 0, 12, 0, 0.1),
        (40, "LNP (40 ug)", 3, 0, 9, 1, 0.2),
    ]

    for dose_ug, label, n_tumors, n_tumors_pos, n_samples, n_samples_pos, pct_indel in table_s3_rows:
        # skip the PBS control row for the LNP formulation record itself,
        # but still keep it for completeness with a NULL formulation_id? -> No:
        # only insert experiment rows tied to the LNP formulation (dose_ug not None)
        if dose_ug is None:
            continue
        # experiments has no natural unique key/index, so guard idempotency
        # manually (same formulation + dose + value_name = already loaded).
        cur.execute(
            """
            SELECT 1 FROM experiments
            WHERE formulation_id = ? AND dose = ? AND value_name = ?
            """,
            (formulation_id, safe_float(dose_ug), "% indel frequency (Cas-analyzer, NGS)"),
        )
        if cur.fetchone():
            continue

        cur.execute(
            """
            INSERT INTO experiments
                (formulation_id, source_dataset, publication_id,
                 cargo_type, target_gene, model_type, delivery_target,
                 route_of_administration, dose, dose_unit,
                 value_name, value, notes)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                formulation_id,
                DATASET_ID,
                publication_id,
                "Cas9 RNP (unmodified)",
                "PD-L1",
                "B16 mouse melanoma (orthotopic tumor)",
                "tumor",
                "intratumoral",
                safe_float(dose_ug),
                "ug",
                "% indel frequency (Cas-analyzer, NGS)",
                safe_float(pct_indel),
                (
                    f"{label}: {n_tumors_pos}/{n_tumors} tumors and "
                    f"{n_samples_pos}/{n_samples} samples showed indel "
                    "frequency >0.1% (Table S3, day 26)."
                ),
            ),
        )


def load_sgrnas(cur, publication_id):
    sgrnas = [
        # sgrna_id, target_sequence, pam, target_gene
        ("lee2022_sg-1", "GCTCCAAAGGACTTGTACG", "TGG", "PD-L1"),
        ("lee2022_sg-2", "GACTTGTACGTGGTGGAGTA", "TGG", "PD-L1"),
        ("lee2022_sg-3", "GTATGGCAGCAACGTCACGA", "TGG", "PD-L1"),
        ("lee2022_scr", "GCTCCAAAGGACTTGTACG", None, "scrambled/control"),
    ]
    for sgrna_id, seq, pam, gene in sgrnas:
        cur.execute(
            """
            INSERT OR IGNORE INTO sgrna_sequences
                (sgrna_id, target_sequence, pam, target_gene, publication_id, source_dataset)
            VALUES (?, ?, ?, ?, ?, ?)
            """,
            (sgrna_id, seq, pam, gene, publication_id, DATASET_ID),
        )


def load_primers(cur, publication_id):
    primers = [
        # primer_name, forward, reverse, purpose
        (
            "PD-L1 target DNA",
            "AGGGAGGTGGCCCACTGATAAT",
            "TCATGGTACTGACTGCAAAGCA",
            "target_locus",
        ),
        (
            "PD-L1 NGS primer",
            "ACACTCTTTCCCTACACGACGCTCTTCCGATCTTGAGGGCTGGTCCTCTTTCC",
            "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTCAGTACACCACTAACGCAAGC",
            "target_locus",
        ),
    ]
    for name, fwd, rev, purpose in primers:
        # pcr_primers has no unique index on primer_name, so guard manually.
        cur.execute("SELECT 1 FROM pcr_primers WHERE primer_name = ?", (name,))
        if cur.fetchone():
            continue
        cur.execute(
            """
            INSERT INTO pcr_primers
                (primer_name, forward_primer, reverse_primer, purpose, publication_id, source_dataset)
            VALUES (?, ?, ?, ?, ?, ?)
            """,
            (name, fwd, rev, purpose, publication_id, DATASET_ID),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", required=True, help="Path to lnp.db")
    parser.add_argument(
        "--local-path",
        default="/home/em3g20/lnp/data/cm1c02844_si_001.pdf",
        help="Local path recorded in source_datasets.local_path",
    )
    args = parser.parse_args()

    conn = sqlite3.connect(args.db)
    conn.execute("PRAGMA foreign_keys = ON")
    cur = conn.cursor()

    try:
        register_source_dataset(cur, args.local_path)
        publication_id = register_publication(cur)
        load_formulation_and_experiments(cur, publication_id)
        load_sgrnas(cur, publication_id)
        load_primers(cur, publication_id)
        conn.commit()
        print(f"Done. publication_id={publication_id}, dataset_id={DATASET_ID}")
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()


if __name__ == "__main__":
    main()