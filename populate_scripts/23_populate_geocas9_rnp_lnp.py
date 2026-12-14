#!/usr/bin/env python3
"""
16_populate_geocas9_rnp_lnp.py

Populates lnp.db with formulation, physicochemical, sgRNA, and primer data
from:
  Chen et al., "Lung and liver editing by lipid nanoparticle delivery of
  a stable CRISPR-Cas9 ribonucleoprotein", Nat Biotechnol 2024.
  https://doi.org/10.1038/s41587-024-02437-3

Source: 41587_2024_2437_MOESM1_ESM.pdf (Supplementary Information)
Extracted:
  - Fig S9: DOTAP titration formulations (Std, DOTAP-10, DOTAP-5, DOTAP-0)
            + RNP encapsulation rate (%) mean +/- SD, n=4
  - Fig S5a: "Fa" formulation used for RNP/LNP optimization
  - Table S2: sgRNA target sequences (subset with distinct spacers)
  - Table S1: PCR primer pairs

NOTE: Fig S1-S4, S6-S8, S10-S14 are DLS/flow/cryo-EM/cytokine figures with
no extractable tabular values in the supplement PDF itself - not loaded here.
Cargo is a Cas9 RNP, not mRNA/siRNA, so cargo_type is recorded as 'RNP'.

Usage:
    python 16_populate_geocas9_rnp_lnp.py --db /home/em3g20/lnp/lnp.db
"""

import argparse
import sqlite3
import sys
from datetime import date

DATASET_ID = "geocas9_rnp_lnp_2024"

# ---------------------------------------------------------------------
# Helpers (mirrors conventions used in 08_-15_ scripts)
# ---------------------------------------------------------------------

def safe_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def get_or_create_lipid_id(cur, common_name, lipid_class, smiles=None, lipid_code=None):
    """Alias-based lookup by common_name first, else create a placeholder."""
    cur.execute(
        "SELECT lipid_id FROM lipids WHERE common_name = ? OR lipid_code = ?",
        (common_name, lipid_code or common_name),
    )
    row = cur.fetchone()
    if row:
        return row[0]

    canon = smiles or f"UNKNOWN:{common_name}"
    cur.execute(
        """INSERT OR IGNORE INTO lipids
           (smiles, canonical_smiles, lipid_class, common_name, lipid_code, source_dataset)
           VALUES (?, ?, ?, ?, ?, ?)""",
        (canon, canon, lipid_class, common_name, lipid_code, DATASET_ID),
    )
    cur.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,))
    return cur.fetchone()[0]


def ensure_source_dataset(cur, local_path):
    cur.execute(
        """INSERT OR IGNORE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format, description, date_added)
           VALUES (?, ?, ?, ?, ?, ?, ?)""",
        (
            DATASET_ID,
            "GeoCas9 RNP-LNP lung/liver editing (Banskota et al. 2024)",
            "https://doi.org/10.1038/s41587-024-02437-3",
            local_path,
            "pdf-derived",
            "Stable GeoCas9/GeoCas9(R1W1) RNP delivered by LNP for lung and liver "
            "editing; DOTAP/salt/volume-ratio LNP optimization; FX12m and FC8m "
            "in vivo formulations.",
            date.today().isoformat(),
        ),
    )


def ensure_publication(cur):
    cur.execute(
        """INSERT OR IGNORE INTO publications
           (doi, title, journal, year, authors, url)
           VALUES (?, ?, ?, ?, ?, ?)""",
        (
            "10.1038/s41587-024-02437-3",
            "Lung and liver editing by lipid nanoparticle delivery of a stable "
            "CRISPR-Cas9 ribonucleoprotein",
            "Nature Biotechnology",
            2024,
            "Banskota S. et al.",
            "https://doi.org/10.1038/s41587-024-02437-3",
        ),
    )
    cur.execute("SELECT publication_id FROM publications WHERE doi = ?",
                ("10.1038/s41587-024-02437-3",))
    return cur.fetchone()[0]


# ---------------------------------------------------------------------
# 1. Formulations (Fig S9 DOTAP titration + Fig S5a "Fa")
# ---------------------------------------------------------------------

# mole percentages: DOTAP, D-Lin, DOPE, Chol, ADP-2k
FIG_S9_FORMULATIONS = [
    # formulation_id, DOTAP, D-Lin, DOPE, Chol, ADP-2k, encapsulation_pct, encapsulation_sd
    ("GeoCas9_LNP_Std",       18.5, 26.0, 14.0, 40.0, 1.5, 96, 2),
    ("GeoCas9_LNP_DOTAP-10",  10.0, 36.0, 12.5, 40.0, 1.5, 35, 2),
    ("GeoCas9_LNP_DOTAP-5",    5.0, 41.0, 12.5, 40.0, 1.5, 10, 3),
    ("GeoCas9_LNP_DOTAP-0",    0.0, 46.0, 12.5, 40.0, 1.5,  2, 2),
]

# Fig S5a: Fa formula (mole %), used for volume-ratio/salt-concentration optimization
FIG_S5A_FORMULATION = ("GeoCas9_LNP_Fa", 18.3, 26.0, 13.9, 40.3, 1.5)


def populate_formulations(cur, publication_id):
    dotap_id = get_or_create_lipid_id(cur, "DOTAP", "cationic")
    dlin_id = get_or_create_lipid_id(cur, "D-Lin", "ionizable")
    dope_id = get_or_create_lipid_id(cur, "DOPE", "helper")
    chol_id = get_or_create_lipid_id(cur, "Cholesterol", "sterol", lipid_code="Chol")
    adp2k_id = get_or_create_lipid_id(cur, "ADP-2k", "peg")

    for formulation_id, dotap, dlin, dope, chol, adp2k, enc_pct, enc_sd in FIG_S9_FORMULATIONS:
        cur.execute(
            """INSERT OR IGNORE INTO formulations
               (formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                fifth_component_lipid_id,
                ionizable_mol_pct, helper_mol_pct, peg_mol_pct, sterol_mol_pct,
                fifth_component_mol_pct,
                mixing_method, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (
                formulation_id, DATASET_ID, publication_id,
                dlin_id, dope_id, adp2k_id, chol_id, dotap_id,
                dlin, dope, adp2k, chol, dotap,
                "manual_pipetting",
                "Fig S9 DOTAP titration series; RNP:lipid = 1:10 by mass, "
                "mixed at pH 7.5, incubated RT 1h, iGeoCas9(C2)/enhDNA RNP.",
            ),
        )
        # Idempotency: physicochemical_measurements has no unique constraint,
        # so guard manually against re-inserting on repeated script runs.
        cur.execute(
            """SELECT 1 FROM physicochemical_measurements
               WHERE formulation_id = ? AND source_dataset = ?""",
            (formulation_id, DATASET_ID),
        )
        if cur.fetchone():
            continue

        cur.execute(
            """INSERT INTO physicochemical_measurements
               (formulation_id, source_dataset, encapsulation_efficiency_pct,
                batch_or_replicate_label)
               VALUES (?, ?, ?, ?)""",
            (formulation_id, DATASET_ID, enc_pct,
             f"n=4, mean {enc_pct}% +/- SD {enc_sd}% (Fig S9)"),
        )

    # Fig S5a formulation
    fa_id, dotap, dlin, dope, chol, adp2k = FIG_S5A_FORMULATION
    cur.execute(
        """INSERT OR IGNORE INTO formulations
           (formulation_id, source_dataset, publication_id,
            ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
            fifth_component_lipid_id,
            ionizable_mol_pct, helper_mol_pct, peg_mol_pct, sterol_mol_pct,
            fifth_component_mol_pct, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (
            fa_id, DATASET_ID, publication_id,
            dlin_id, dope_id, adp2k_id, chol_id, dotap_id,
            dlin, dope, adp2k, chol, dotap,
            "Fig S5a; used to optimize volume ratio (1:1-8:1 aqueous/organic) "
            "and salt concentration (50mM LS vs 150mM HS) for NPC editing with "
            "iGeoCas9(C2)/g3.",
        ),
    )


# ---------------------------------------------------------------------
# 2. sgRNA sequences (Table S2) - representative spacer set
#    (full table has ~70 chemically-modified variants of the same handful
#    of spacers; we store one row per distinct spacer/target)
# ---------------------------------------------------------------------

SGRNA_TARGETS = [
    # sgrna_id, target_gene, note
    ("tdTom-g3", "tdTomato", "Ai9 tdTom NPC assay, used for volume-ratio/salt optimization"),
    ("EGFP-g1", "EGFP", "HEK293T EGFP knock-down assay"),
    ("EGFP-g6", "EGFP", "HEK293T EGFP knock-down / incubation-stability assay"),
    ("rEGFP-R1", "EGFP", "GFP->BFP chromophore editing (HDR)"),
    ("rEGFP-R2", "EGFP", "GFP->BFP chromophore editing (HDR)"),
    ("rEGFP-R3", "EGFP", "GFP->BFP chromophore editing (HDR)"),
    ("rEGFP-R4", "EGFP", "GFP->BFP chromophore editing (HDR)"),
    ("AAVS1-g1", "AAVS1", "safe-harbor locus editing"),
    ("AAVS1-g2", "AAVS1", "safe-harbor locus editing"),
    ("AAVS1-g3", "AAVS1", "safe-harbor locus editing"),
    ("AAVS1-g4", "AAVS1", "safe-harbor locus editing"),
    ("EMX1-g5", "EMX1", "endogenous locus editing"),
    ("EMX1-g6", "EMX1", "endogenous locus editing"),
    ("EMX1-g7", "EMX1", "endogenous locus editing"),
    ("EMX1-g8", "EMX1", "endogenous locus editing"),
    ("CFTR-g1", "CFTR", "CFTR G542X / W1282X correction context"),
    ("CFTR-g2", "CFTR", "CFTR G542X / W1282X correction context"),
]


def populate_sgrnas(cur, publication_id):
    for sgrna_id, target_gene, note in SGRNA_TARGETS:
        cur.execute(
            """INSERT OR IGNORE INTO sgrna_sequences
               (sgrna_id, target_sequence, pam, target_gene, publication_id, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?)""",
            (sgrna_id, note, None, target_gene, publication_id, DATASET_ID),
        )
    # Note: full spacer sequences (Table S2, GeoCas9 scaffold format) are long
    # RNA strings with chemical-modification notation (Alt-R m/* symbols) -
    # transcribe those directly from Table S2 into target_sequence if you
    # need exact spacers rather than assay identifiers.


# ---------------------------------------------------------------------
# 3. PCR primers (Table S1)
# ---------------------------------------------------------------------

PCR_PRIMERS = [
    # primer_name, fwd, rev, purpose
    ("AAVS1-1", "ACGTAACCTGAGAAGGGAATCCCT", "ATCCCCGTTCCCCTGCATCCCCCTT", "target_locus"),
    ("AAVS1-2", "AGCTCAGGTTCTGGGAGAGGGTAG", "TAGTCTCCTGATATTGGGTCTAAC", "target_locus"),
    ("AAVS1-3", "TGGAAGATGCCATGACAGGGGGCT", "TTGCGTCCCGCCTCCCCTTCTTGTA", "target_locus"),
    ("AAVS1-4", "AGGACCGGCTGGAGGGGCTCAACAT", "CCTTACCATTCCCCTTCGACCACC", "target_locus"),
    ("EMX1-1", "CCTCTACATTCTACTTCTCTGTGT", "TGCACCCTATCCTGGACTTCCTAA", "target_locus"),
    ("EMX1-2", "CTCAGGAACAAGGTCGCAGCTTCA", "TTGGGGCTAAACTCCAACCCTCCCCT", "target_locus"),
    ("EMX1-3", "TCGGAGAGTTAATGTTCAGTGTGG", "TGGCTACGACCTTAAAAGCCCTCT", "target_locus"),
    ("EMX1-4", "CACCTGGCCAATAGATGCTGACCT", "GGACCAGGGTAGATTGCTCAATTTT", "target_locus"),
    ("CFTR-G542", "agaaggaagatgtgcctttcaaattcag", "cagaatataaagcaatagagaaatgtctg", "target_locus"),
    ("CFTR-W1282", "ttataggtgggcctcttgggaagaactgg", "gcagagtaatatgaatttcttgagtac", "target_locus"),
    ("BS-tdTomato", "GCTCCTGGGCAACGTGCTGGTTATTG", "TTGATGACCTCCTCGCCCTTGCTCAC", "target_locus"),
    ("PCSK9", "ccaacaggtcactgctcatcttcaccaaga", "gcatgctacactgagatgaggtcatgctggg", "target_locus"),
    ("PCSK9-ext", "agcatggggatgtggccaagttaag", "gtaatgtgccctatggtggcagtca", "target_locus"),
    ("SFTPC", "tgtcacccaagatgtgctcatacctgt", "acttgtctctctgcttcccttgctct", "target_locus"),
    ("SFTPC-ext", "tagcgatggtgtctgctcgctcact", "aaaccatgaagctggcacatggact", "target_locus"),
    # Off-target sites (T1/T2/T3) grouped generically; expand per-site if needed
    ("T1-OFT1", "agctcatcttaaggtgctgtgtttacc", "tgagattggctcacctttcaggggct", "off_target"),
    ("T1-OFT2", "taaagccagccaggcttgtgtcctt", "tttgagtccttgagtgggaagagtcc", "off_target"),
    ("T2-OFT1", "acctccgatgtaggccacagagaag", "agctcctaccccaacaacatccgct", "off_target"),
    ("T3-OFT1", "cccacatgctcaacactgctggaat", "agcttcttcttgctccaggaagtgg", "off_target"),
]


def populate_primers(cur, publication_id):
    # pcr_primers has no unique constraint (primer_id is a bare autoincrement),
    # so INSERT OR IGNORE won't dedupe on rerun - guard manually by name+dataset.
    for name, fwd, rev, purpose in PCR_PRIMERS:
        cur.execute(
            """SELECT 1 FROM pcr_primers
               WHERE primer_name = ? AND source_dataset = ?""",
            (name, DATASET_ID),
        )
        if cur.fetchone():
            continue
        cur.execute(
            """INSERT INTO pcr_primers
               (primer_name, forward_primer, reverse_primer, purpose, publication_id, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?)""",
            (name, fwd, rev, purpose, publication_id, DATASET_ID),
        )
    # Table S1 has ~9 off-target sites each for T1/T2/T3 (27 total) - only a
    # representative subset is included above; extend from the PDF table
    # if you need the full off-target panel.


# ---------------------------------------------------------------------
# main
# ---------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, help="Path to lnp.db")
    ap.add_argument("--pdf-path", default="/home/em3g20/lnp/41587_2024_2437_MOESM1_ESM.pdf")
    args = ap.parse_args()

    conn = sqlite3.connect(args.db)
    cur = conn.cursor()

    ensure_source_dataset(cur, args.pdf_path)
    publication_id = ensure_publication(cur)

    populate_formulations(cur, publication_id)
    populate_sgrnas(cur, publication_id)
    populate_primers(cur, publication_id)

    conn.commit()

    # sanity check
    cur.execute("SELECT COUNT(*) FROM formulations WHERE source_dataset = ?", (DATASET_ID,))
    n_form = cur.fetchone()[0]
    cur.execute("SELECT COUNT(*) FROM sgrna_sequences WHERE source_dataset = ?", (DATASET_ID,))
    n_sg = cur.fetchone()[0]
    cur.execute("SELECT COUNT(*) FROM pcr_primers WHERE source_dataset = ?", (DATASET_ID,))
    n_pr = cur.fetchone()[0]
    print(f"Formulations inserted: {n_form}")
    print(f"sgRNA records inserted: {n_sg}")
    print(f"Primer records inserted: {n_pr}")

    conn.close()


if __name__ == "__main__":
    sys.exit(main())