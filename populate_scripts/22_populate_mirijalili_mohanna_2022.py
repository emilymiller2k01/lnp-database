#!/usr/bin/env python3
"""
Loader for:
Mirjalili Mohanna et al., "LNP-mediated delivery of CRISPR RNP for
wide-spread in vivo genome editing in mouse cornea", J. Control. Release
350 (2022) 401-413. doi:10.1016/j.jconrel.2022.08.042

Populates: source_datasets, publications, lipids, formulations,
physicochemical_measurements, experiments, sgrna_sequences, pcr_primers.

All quantitative values below are transcribed directly from the Results
section of the main PDF (not the supplementary docx, which only contains
Table S1 gRNA/template sequences and Table S2 mouse numbers). See notes
field on each experiments row for the figure/section it came from.

Usage:
    python3 21_populate_mirijalili_mohanna_2022.py /home/em3g20/lnp/lnp.db
"""
import sqlite3
import sys

DB_PATH = sys.argv[1] if len(sys.argv) > 1 else "/home/em3g20/lnp/lnp.db"
DATASET_ID = "mirjalili_mohanna_2022_cornea"

def main():
    con = sqlite3.connect(DB_PATH)
    con.execute("PRAGMA foreign_keys = ON;")
    cur = con.cursor()

    # ---------------------------------------------------------------
    # -2. Discover which tables actually exist in this database.
    #     sgrna_sequences / pcr_primers are optional in this deployment
    #     (removed on purpose) - skip those sections gracefully instead
    #     of erroring, and say so.
    # ---------------------------------------------------------------
    existing_tables = {
        row[0] for row in cur.execute(
            "SELECT name FROM sqlite_master WHERE type='table'"
        ).fetchall()
    }
    required_core = {"source_datasets", "publications", "lipids",
                      "formulations", "physicochemical_measurements",
                      "experiments"}
    missing_core = required_core - existing_tables
    if missing_core:
        sys.exit(
            f"ERROR: this database is missing core table(s): "
            f"{sorted(missing_core)}. Check you're pointing at the "
            f"right lnp.db and that the schema has been applied."
        )
    have_sgrna = "sgrna_sequences" in existing_tables
    have_primers = "pcr_primers" in existing_tables
    for name, have in [("sgrna_sequences", have_sgrna),
                        ("pcr_primers", have_primers)]:
        if not have:
            print(f"NOTE: '{name}' table not found in this database - "
                  f"skipping that section.")

    # ---------------------------------------------------------------
    # -1. Make this script safely re-runnable: clear any rows this
    #     dataset previously inserted into tables that lack a natural
    #     unique key (experiments, physicochemical_measurements,
    #     pcr_primers). lipids/formulations/source_datasets/
    #     sgrna_sequences are already deduplicated via UNIQUE/PK + OR
    #     IGNORE, so they don't need this.
    # ---------------------------------------------------------------
    for tbl in ["experiments", "physicochemical_measurements"]:
        cur.execute(f"DELETE FROM {tbl} WHERE source_dataset = ?", (DATASET_ID,))
    if have_primers:
        cur.execute("DELETE FROM pcr_primers WHERE source_dataset = ?", (DATASET_ID,))

    # ---------------------------------------------------------------
    # 0. source_datasets
    # ---------------------------------------------------------------
    cur.execute("""
        INSERT OR IGNORE INTO source_datasets
            (dataset_id, dataset_name, source_url, local_path, file_format,
             description, n_records)
        VALUES (?,?,?,?,?,?,?)
    """, (
        DATASET_ID,
        "Mirjalili Mohanna et al. 2022 - LNP-RNP CRISPR mouse cornea",
        "https://doi.org/10.1016/j.jconrel.2022.08.042",
        "/mnt/user-data/uploads/1-s2_0-S0168365922005491-main.pdf",
        "pdf-derived",
        "Incisive Delivery System LNP encapsulating pre-complexed SpCas9 "
        "RNP + ssDNA HDR template; tdTomato reporter and Sey/Pax6 "
        "correction strategies tested ex vivo (cortical neurons) and "
        "in vivo (mouse cornea, intrastromal injection).",
        None,
    ))

    # ---------------------------------------------------------------
    # 1. publications
    # ---------------------------------------------------------------
    cur.execute("""
        INSERT OR IGNORE INTO publications
            (doi, pmid, title, journal, year, authors, url)
        VALUES (?,?,?,?,?,?,?)
    """, (
        "10.1016/j.jconrel.2022.08.042",
        None,
        "LNP-mediated delivery of CRISPR RNP for wide-spread in vivo "
        "genome editing in mouse cornea",
        "Journal of Controlled Release",
        2022,
        "Mirjalili Mohanna SZ, Djaksigulova D, Hill AM, Wagner PK, "
        "Simpson EM, Leavitt BR",
        "https://doi.org/10.1016/j.jconrel.2022.08.042",
    ))
    pub_id = cur.execute(
        "SELECT publication_id FROM publications WHERE doi = ?",
        ("10.1016/j.jconrel.2022.08.042",),
    ).fetchone()[0]

    # ---------------------------------------------------------------
    # 2. lipids (Incisive DS empty-LNP composition)
    #    SMILES below are PubChem-verified (user-confirmed):
    #      DODMA       - PubChem CID 5311501
    #      DOPE        - PubChem CID 445068
    #      DSPC        - PubChem CID 452110
    #      Cholesterol - PubChem CID 5997
    # ---------------------------------------------------------------
    lipids = [
        # (smiles, canonical_smiles, class, common_name, code)
        ("CCCCCCCC/C=C\\CCCCCCCCOCC(CN(C)C)OCCCCCCCC/C=C\\CCCCCCCC",
         "CCCCCCCC/C=C\\CCCCCCCCOCC(CN(C)C)OCCCCCCCC/C=C\\CCCCCCCC",
         "ionizable", "DODMA (1,2-dioleyloxy-3-dimethylaminopropane)", "DODMA"),
        ("CCCCCCCC/C=C\\CCCCCCCC(=O)OC[C@H](COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC",
         "CCCCCCCC/C=C\\CCCCCCCC(=O)OC[C@H](COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC",
         "helper", "DOPE (1,2-dioleoyl-sn-glycero-3-phosphoethanolamine)", "DOPE"),
        ("CCCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC",
         "CCCCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC",
         "helper", "DSPC (1,2-distearoyl-sn-glycero-3-phosphocholine)", "DSPC"),
        ("CC(C)CCCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C",
         "CC(C)CCCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C",
         "sterol", "Cholesterol", "CHOL"),
    ]
    lipid_ids = {}
    for smiles, canon, lclass, name, code in lipids:
        cur.execute("""
            INSERT OR IGNORE INTO lipids
                (smiles, canonical_smiles, lipid_class, common_name,
                 lipid_code, source_dataset)
            VALUES (?,?,?,?,?,?)
        """, (smiles, canon, lclass, name, code, DATASET_ID))
        lipid_ids[code] = cur.execute(
            "SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,)
        ).fetchone()[0]

    # ---------------------------------------------------------------
    # 3. formulations
    #    Single empty-LNP composition (DODMA/DOPE/DSPC/Chol 20/30/10/40
    #    mol%) used across all ex vivo + in vivo experiments in this
    #    paper. Two "cargo ratio" variants exist (tdTomato vs Sey
    #    strategy) but the lipid mol% is identical, so one formulation
    #    row covers it; cargo-specific ratios are noted per experiment.
    # ---------------------------------------------------------------
    formulation_id = "mirjalili_mohanna_2022_incisiveDS"
    cur.execute("""
        INSERT OR IGNORE INTO formulations
            (formulation_id, source_dataset, publication_id,
             ionizable_lipid_id, helper_lipid_id, peg_lipid_id,
             sterol_lipid_id,
             ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
             mixing_method, aqueous_buffer, notes)
        VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)
    """, (
        formulation_id, DATASET_ID, pub_id,
        lipid_ids["DODMA"], lipid_ids["DSPC"], None, lipid_ids["CHOL"],
        20.0, 10.0, 40.0, None,   # DODMA 20 / DOPE 30 / DSPC 10 / Chol 40
        "microfluidic (Ignite mixer, Precision Nanosystems; 20 mL/min TFR, 3:1 aqueous:lipid)",
        "25 mM sodium acetate, pH 4",
        "Incisive Delivery System (DS). Lipid mol ratio DODMA/DOPE/DSPC/"
        "Chol = 20/30/10/40 (helper_mol_pct here is DSPC only; DOPE is "
        "stored separately via fifth_component_lipid_id/"
        "fifth_component_mol_pct below since this schema only has one "
        "helper-lipid slot but this formulation has two phospholipids). "
        "Cargo: pre-complexed SpCas9 RNP + gRNA(s) + ssDNA HDR template, "
        "added to empty LNPs at 0.55 v/v (tdTomato cargo/LNP) or 0.33 v/v "
        "(Pax6/Sey cargo/LNP).",
    ))

    cur.execute("""
        UPDATE formulations
        SET fifth_component_lipid_id = ?,
            fifth_component_mol_pct = ?
        WHERE formulation_id = ?
    """, (lipid_ids["DOPE"], 30.0, formulation_id))

    # ---------------------------------------------------------------
    # 4. physicochemical_measurements
    #    Size/PDI reported only for the luciferase non-targeting RNP LNP
    #    (used as the representative characterization batch, Fig. S1).
    # ---------------------------------------------------------------
    cur.execute("""
        INSERT INTO physicochemical_measurements
            (formulation_id, source_dataset, size_nm, pdi,
             total_flow_rate, batch_or_replicate_label)
        VALUES (?,?,?,?,?,?)
    """, (
        formulation_id, DATASET_ID, 151.6, 0.39, 20.0,
        "luciferase non-targeting RNP LNP, Malvern Zetasizer Nano S (Fig. S1)",
    ))

    # ---------------------------------------------------------------
    # 5. experiments
    #    One row per reported quantitative outcome. value_name records
    #    what was measured; value is the mean as printed in the text.
    #    Every value below is quoted verbatim from the Results section
    #    (Sections 3.1-3.7) of the main PDF - see notes for the exact
    #    figure. The one exception is the final in-vivo Sey-correction
    #    row: the paper reports no numeric percentage there, only "not
    #    detected", so value is left NULL rather than invented as 0.0.
    # ---------------------------------------------------------------
    experiments = [
        # cargo_type, target_gene, model_type, delivery_target, route,
        # dose, dose_unit, value_name, value, batch/individual, notes
        ("RNP+ssDNA", "Rosa26/tdTomato", "ex vivo mouse cortical neurons",
         "cortical neurons", "in vitro transfection", 100.0, "nM RNP",
         "% tdTomato positive cells", 4.3,
         "batch", "Section 3.1, p.406: 'tdTomato was expressed at an "
         "average 4.3% +/- 1.5% SD of total cells' (Fig. 1d)"),
        ("RNP+ssDNA", "Pax6 (Sey)", "ex vivo Fey mouse cortical neurons",
         "cortical neurons", "in vitro transfection", 50.0, "nM RNP:50 nM template",
         "% FLAG positive of total cells", 15.0,
         "batch", "Section 3.2, p.406: 50:50 nM condition, 15% +/- 1.7% "
         "SD of total cells (Fig. 2c)"),
        ("RNP+ssDNA", "Pax6 (Sey)", "ex vivo Fey mouse cortical neurons",
         "cortical neurons", "in vitro transfection", 100.0, "nM RNP:50 nM template",
         "% FLAG positive of total cells", 22.0,
         "batch", "Section 3.2, p.406: 100:50 nM condition, 22% +/- 2.6% "
         "SD of total cells (Fig. 2c)"),
        ("RNP+ssDNA", "Pax6 (Sey)", "ex vivo Fey mouse cortical neurons",
         "cortical neurons", "in vitro transfection", 50.0, "nM RNP:50 nM template",
         "% FLAG positive of PAX6+ cells", 28.0,
         "batch", "Section 3.2, p.406: 50:50 nM condition, 28% +/- 2% SD "
         "of PAX6 positive cells (Fig. 2d)"),
        ("RNP+ssDNA", "Pax6 (Sey)", "ex vivo Fey mouse cortical neurons",
         "cortical neurons", "in vitro transfection", 100.0, "nM RNP:50 nM template",
         "% FLAG positive of PAX6+ cells", 38.0,
         "batch", "Section 3.2, p.406: 100:50 nM condition, 38% +/- 5.1% "
         "SD of PAX6 positive cells (Fig. 2d)"),
        ("RNP+ssDNA", "Pax6 (Sey)", "ex vivo Fey mouse cortical neurons",
         "cortical neurons", "in vitro transfection", 100.0, "nM RNP:50 nM template",
         "% Sey variant correction (Sanger)", 17.0,
         "batch", "Section 3.3, p.406: 'the variant correction and PAM "
         "modification were 17% and 28%, respectively, after a single "
         "treatment...with the 100:50 nM condition' (Fig. 3a)"),
        ("RNP+ssDNA", "Pax6 (Sey)", "ex vivo Fey mouse cortical neurons",
         "cortical neurons", "in vitro transfection", 100.0, "nM RNP:50 nM template",
         "% PAM modification (Sanger)", 28.0,
         "batch", "Section 3.3, p.406: same sentence as above (Fig. 3a)"),
        ("RNP+ssDNA", "Rosa26/tdTomato", "ex vivo mouse cortical neurons",
         "cortical neurons", "in vitro transfection, repeated dose", 50.0, "nM RNP (x2)",
         "% tdTomato positive cells", 30.0,
         "batch", "Section 3.4, p.407: 'a significant increase in "
         "tdTomato levels from 7% +/- 4.7% SD to 30% +/- 11% SD "
         "following the second treatment' (Fig. 4b)"),
        ("RNP+ssDNA", "Pax6 (Sey)", "ex vivo Fey mouse cortical neurons",
         "cortical neurons", "in vitro transfection, repeated dose", 50.0, "nM RNP:50 nM template (x2)",
         "% FLAG positive of PAX6+ cells", 35.0,
         "batch", "Section 3.4, p.407: '...increased to 14.5% +/- 3% SD "
         "and 35% +/- 5.2% SD, respectively, with repeated treatment' "
         "(Fig. 4d,e)"),
        ("RNP+ssDNA", "Rosa26/tdTomato", "in vivo C57BL/6J-Fey/WT mouse cornea",
         "cornea (stroma/endothelium)", "intrastromal injection", None, None,
         "% tdTomato positive cells (Fey)", 6.2,
         "individual", "Section 3.6, p.409: 'in vivo genome editing in "
         "the Fey corneas resulted in tdTomato expression in 6.2% +/- "
         "2.9% SD of stromal and endothelial cells', 21 d post-injection "
         "(Fig. 6d)"),
        ("RNP+ssDNA", "Rosa26/tdTomato", "in vivo C57BL/6J-Fey/WT mouse cornea",
         "cornea (stroma/endothelium)", "intrastromal injection", None, None,
         "% tdTomato positive cells (WT)", 13.1,
         "individual", "Section 3.6, p.409: '...increased to 13.1% +/- "
         "2.2% SD for the WT corneas', 21 d post-injection (Fig. 6d)"),
        ("RNP+ssDNA", "Pax6 (Sey)", "in vivo Fey mouse cornea",
         "cornea", "intrastromal injection", None, None,
         "% Sey correction (Sanger, in vivo)", None,
         "individual", "Section 3.7, p.411: 'Sanger sequencing did not "
         "detect any genomic modifications in the analyzed corneas, "
         "implying that the genome editing events, if any, were below "
         "the detection threshold of this technique.' No numeric "
         "percentage is reported - value left NULL rather than assumed "
         "0 (Fig. 7)."),
    ]
    for row in experiments:
        cur.execute("""
            INSERT INTO experiments
                (formulation_id, source_dataset, publication_id,
                 cargo_type, target_gene, model_type, delivery_target,
                 route_of_administration, dose, dose_unit, value_name,
                 value, batch_or_individual_or_barcoded, notes)
            VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)
        """, (formulation_id, DATASET_ID, pub_id, *row))

    # ---------------------------------------------------------------
    # 6. sgrna_sequences (Table S1, supplementary docx) - only if the
    #    table exists in this database.
    # ---------------------------------------------------------------
    if have_sgrna:
        sgrnas = [
            ("Sp_Ai9_L", "AAAGAAUUGAUUUGAUACCG", None, "Rosa26/tdTomato"),
            ("eloxP",    "GUAUGCUAUACGAAGUUAUU", None, "Rosa26/tdTomato"),
            ("cgEMS48",  "GUCUGGAUCUGCGACUCUAG", None, "Rosa26/tdTomato"),
            ("cgEMS49",  "UCAAUGUAUCUUAUCAUGUC", None, "Rosa26/tdTomato"),
            ("cgEMS4",   "CAGUUCUAACUGAGAAGACU", None, "Pax6 (Sey)"),
            ("Luciferase_nontargeting", "CUUCGAAAUGUCCGUUGGGU", None, "none (non-targeting control)"),
        ]
        for sgrna_id, seq, pam, gene in sgrnas:
            cur.execute("""
                INSERT OR IGNORE INTO sgrna_sequences
                    (sgrna_id, target_sequence, pam, target_gene,
                     publication_id, source_dataset)
                VALUES (?,?,?,?,?,?)
            """, (sgrna_id, seq, pam, gene, pub_id, DATASET_ID))

    # ---------------------------------------------------------------
    # 7. pcr_primers (genotyping / Sanger sequencing primers, Methods
    #    2.1, 2.7) - only if the table exists in this database.
    # ---------------------------------------------------------------
    if have_primers:
        primers = [
            ("3xFLAG genotyping (oEMS6145/6146)", "GATTCTCCAGTTCAGGCACC",
             "CTCAGTGTTGCCCGGATAGA", "genotyping"),
            ("Sey region amplification (oEMS6071/6075)", "TCACTCTATTTTCCCAACACAGCC",
             "GCAAAATATAAGCATCCCAGTGCAT", "target_locus"),
        ]
        for name, fwd, rev, purpose in primers:
            cur.execute("""
                INSERT INTO pcr_primers
                    (primer_name, forward_primer, reverse_primer, purpose,
                     publication_id, source_dataset)
                VALUES (?,?,?,?,?,?)
            """, (name, fwd, rev, purpose, pub_id, DATASET_ID))
        # Unidirectional sequencing primer (no reverse primer)
        cur.execute("""
            INSERT INTO pcr_primers
                (primer_name, forward_primer, reverse_primer, purpose,
                 publication_id, source_dataset)
            VALUES (?,?,?,?,?,?)
        """, ("Sanger sequencing primer oEMS6299", "ATGCCGTTCCGATTTCTC",
              None, "sequencing", pub_id, DATASET_ID))

    con.commit()
    print(f"Loaded data from {DATASET_ID} into {DB_PATH}")
    n_ds = cur.execute(
        "SELECT COUNT(*) FROM source_datasets WHERE dataset_id = ?",
        (DATASET_ID,)
    ).fetchone()[0]
    print(f"  source_datasets: {n_ds} row(s)")
    tables_to_report = ["lipids", "formulations",
                        "physicochemical_measurements", "experiments"]
    if have_sgrna:
        tables_to_report.append("sgrna_sequences")
    if have_primers:
        tables_to_report.append("pcr_primers")
    for tbl in tables_to_report:
        n = cur.execute(
            f"SELECT COUNT(*) FROM {tbl} WHERE source_dataset = ?",
            (DATASET_ID,)
        ).fetchone()[0]
        print(f"  {tbl}: {n} row(s) tagged to this dataset")
    n_pub = cur.execute(
        "SELECT COUNT(*) FROM publications WHERE doi = ?",
        ("10.1016/j.jconrel.2022.08.042",)
    ).fetchone()[0]
    print(f"  publications: {n_pub} row(s)")
    con.close()

if __name__ == "__main__":
    main()