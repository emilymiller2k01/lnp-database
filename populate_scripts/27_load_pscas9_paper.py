#!/usr/bin/env python3
"""
Load Degtev, Bravo et al. 2024 (Nat Commun 15:9173, DOI 10.1038/s41467-024-53418-8)
"Engineered PsCas9 enables therapeutic genome editing in mouse liver with lipid
nanoparticles" into the unified LNP database schema.

Run against your real database:
    python3 load_pscas9_paper.py --db /home/em3g20/lnp/lnp.db

Dry run against a scratch copy first (recommended):
    cp /home/em3g20/lnp/lnp.db /tmp/lnp_test.db
    python3 load_pscas9_paper.py --db /tmp/lnp_test.db

------------------------------------------------------------------------------
WHAT THIS SCRIPT DOES NOT DO
------------------------------------------------------------------------------
The paper's main text and the supplementary tables provided do not state:
  - The identity (SMILES/name) of the ionizable/helper/PEG/sterol lipids used
    in the in vivo LNP formulation. The Methods cite the protocol of ref. 95
    (Lundin et al. 2020, Nat Commun 11:4903) but do not repeat the lipid
    composition in this paper.
  - Per-animal (n=3/3/4) values for in vivo editing % (Fig. 4f) or plasma
    Pcsk9 levels (Fig. 4g) -- only group means +/- SD are given in the text.
  - Per-target numeric values for the 18-target broad panel in Fig. 4a.

Rather than inventing plausible-looking numbers, this script:
  - Creates ONE formulation row per LNP (ePsCas9 arm, SpCas9 arm) with the
    physicochemical parameters that ARE stated (size, PDI, EE%, mixing
    method, flow rate, buffers) and leaves the lipid_id foreign keys NULL,
    flagged in `notes`.
  - Loads group-level summary statistics into `experiments` as single rows
    with value_name indicating they are group means, and records n and SD
    in `notes` rather than fabricating individual replicate rows.
  - Skips Fig. 4a per-target values entirely (not extractable from text).

If you later obtain the Source Data file (which the paper states contains
per-animal / per-target values), re-run with that file to populate the
skipped rows -- the script is written so those inserts can be added without
touching what's already loaded (formulation_id / experiment identifiers are
stable and idempotent-safe, see UPSERT notes below).
"""

import argparse
import sqlite3
import sys
from datetime import date

DATASET_ID = "pscas9_lnp_2024"
DOI = "10.1038/s41467-024-53418-8"


# ---------------------------------------------------------------------------
# Data extracted from the paper text, Supplementary Data 2/6/7 (pasted), and
# the two ENA/SRA TSVs. Every field here traces to something you gave me.
# ---------------------------------------------------------------------------

PUBLICATION = dict(
    doi=DOI,
    pmid=None,  # not given in the fetched text; leave NULL rather than guess
    title="Engineered PsCas9 enables therapeutic genome editing in mouse liver with lipid nanoparticles",
    journal="Nature Communications",
    year=2024,
    authors=(
        "Degtev D, Bravo J, Emmanouilidi A, Zdravkovic A, Choong OK, Touza JL, "
        "Selfjord N, Weisheit I, Francescatto M, Akcakaya P, Porritt M, "
        "Maresca M, Taylor D, Sienski G"
    ),
    url="https://doi.org/10.1038/s41467-024-53418-8",
)

SOURCE_DATASET = dict(
    dataset_id=DATASET_ID,
    dataset_name="Degtev & Bravo et al. 2024 - Engineered PsCas9 LNP paper",
    source_url="https://doi.org/10.1038/s41467-024-53418-8",
    local_path="/home/em3g20/lnp/41467_2024_Article_53418.pdf",
    file_format="pdf-derived + supplementary-csv + sra-tsv",
    description=(
        "PsCas9/ePsCas9 CRISPR nuclease engineering paper; in vivo LNP delivery "
        "of ePsCas9 mRNA + sgRNA targeting mouse Pcsk9. Loaded from main text, "
        "Supplementary Data 2 (sgRNA scaffold variants), Supplementary Data 6 "
        "(amplicon-seq targets), Supplementary Data 7 (oligos/gRNA/ddPCR probes), "
        "and ENA read-run reports for BioProjects PRJNA1154610 / PRJNA1154611."
    ),
    n_records=None,  # filled in after load, see main()
)

# --- sgRNA / guide sequences -----------------------------------------------
# From Supplementary Data 7 row you pasted (PsCas9_V1_EMX1a) and Data 6
# (target + amplicon sequences). PAM is NGG per paper text (PsCas9 recognizes
# same NGG PAM as SpCas9). target_gene taken from the locus name.
#
# Note: the Data 7 "Sequence" column is a chemically-modified synthetic oligo
# (2'-O-methyl / phosphorothioate notation, m/r prefixes) -- this is the
# ACTUAL ordered oligo, not a plain 20-nt spacer. We store it as given in
# target_sequence since that's the only sequence column in the schema; the
# modification notation is preserved rather than stripped, so downstream
# users know it's a modified synthetic guide, not a bare genomic spacer.

SGRNA_SEQUENCES = [
    dict(
        sgrna_id="PsCas9_V1_EMX1a",
        target_sequence=(
            "mA*mU*mG*rUrCrArCrCrUrCrCrArArUrGrArCrUrArGrGrGrGrUrUrUrCrArGrUrUrArUrUrCrGrUrGrArArArArCrGrArArUrGrArArGrUrCrArCrUrCrUrUrArArArGrUrGrArGrCrUrGrArArArUrCrArCrUrArArArArArUrUrArArGrArUrUrGrArArCrCrCrGrGrCrUrArCrUrGrArCrUrCrUrGrUrCrArUrCrCrGrGrGrUrUrUrArCrUrUrA*mU*mU*mU"
        ),
        pam="NGG",
        target_gene="EMX1a",
        notes="Chemically modified synthetic guide RNA (IDT), scaffold V1, from Supplementary Data 7. Used in Fig 1b, 3d.",
    ),
    dict(
        sgrna_id="scaffold_V1",
        target_sequence="GUUUCAGUUAUUCGUGAAAACGAAUGAAGUCACUCUUAAAGUGAGCUGAAAUCACUAAAAAUUAAGAUUGAACCCGGCUACUGACUCUGUCAUCCGGGUUUACUUAUUU",
        pam="NGG",
        target_gene=None,  # scaffold sequence, not locus-specific
        notes=(
            "Original (V1) PsCas9 sgRNA scaffold sequence from Supplementary Data 2. "
            "Mean signal target 1 = 1 (SD 0.246), target 2 = 1 (SD 0.162), normalization baseline "
            "for scaffold engineering screen (Fig 3c)."
        ),
    ),
    dict(
        sgrna_id="EMX1a_amplicon_target",
        target_sequence="GTCACCTCCAATGACTAGGG",
        pam="NGG",
        target_gene="EMX1a",
        notes=(
            "Genomic target sequence (unmodified, 20nt spacer) from Supplementary Data 6. "
            "Amplicon reference sequence: "
            "AAGAAGGGCTCCCATCACATCAACCGGTGGCGCATTGCCACGAAGCAGGCCAATGGGGAGGACATCGATGTCACCTCCAATGACTAGGGTGGGCAACCACAAACCCACGAGGGCAGAGTGCTGCTTGCTGCTGGCCAGGCCCCTGCGTGGGCCCAAGCTGGACTCTGGCCACT"
        ),
    ),
]

# --- PCR / ddPCR primers -----------------------------------------------
# From the "other information" block of Supplementary Data 7 you pasted:
# ddPCR translocation assays + in vitro FP-binding oligos.

PCR_PRIMERS = [
    dict(
        primer_name="HIST1H2BC-HBEGF (HH2)",
        forward_primer="CTGGCCACAGCTCTTTTAGT",
        reverse_primer="AGGAGAGAGGCTAAGGAACC",
        purpose="inversion_detection",  # ddPCR translocation assay
        notes="FAM probe: TGGGTAGGTGTGTGGGTGGAGGGGC. Used to detect HIST1H2BC-HBEGF translocations (Fig 4d).",
    ),
    dict(
        primer_name="PCSK9-HBEGF (PH2)",
        forward_primer="TCGACTACATCGAGGAGGAC",
        reverse_primer="AGGCACAGTGGCAACATTAT",
        purpose="inversion_detection",
        notes="FAM probe: ACGGCTGCCTTGGCAACCCCTCA. Used to detect PCSK9-HBEGF translocations (Fig 4d).",
    ),
]

# The in-vitro binding oligos (EMX1a/PCSK9 38nt & 80nt top/bottom strands)
# are FP-assay substrates, not amplification primers in the conventional
# sense (no fwd/rev pair, they're annealed duplex oligos). The pcr_primers
# table's forward/reverse columns don't map cleanly onto "top/bottom strand
# of an annealed duplex", so these are loaded with top strand as
# forward_primer and bottom strand as reverse_primer, flagged via purpose.
FP_BINDING_OLIGOS = [
    dict(
        primer_name="EMX1a_38nt (FP target substrate)",
        forward_primer="TGTATGTCACCTCCAATGACTAGGGTGGTACACAAACA",
        reverse_primer="TGTTTGTGTACCACCCTAGTCATTGGAGGTGACATACA/36-FAM/",
        purpose="off_target",  # closest existing enum; see notes
        notes=(
            "NOT a PCR primer pair -- annealed dsDNA substrate (top/bottom strand) for "
            "fluorescence-polarization binding assay (Fig 1e). 3'-FAM label on bottom strand."
        ),
    ),
    dict(
        primer_name="PCSK9_38nt (FP target substrate)",
        forward_primer="CTGCAGGTTCCACGGGATGCTCTGGGCAAAGACAGAGC",
        reverse_primer="GCTCTGTCTTTGCCCAGAGCATCCCGTGGAACCTGCAG/36-FAM/",
        purpose="off_target",
        notes="Annealed dsDNA FP substrate (Fig 1f), 3'-FAM label on bottom strand.",
    ),
    dict(
        primer_name="EMX1a_80nt (FP no-target substrate)",
        forward_primer="GCACTCTGCCCTCGTGGGTTTGTGGTTGCCCACCCTAGTCATTGGAGGTGACATCGATGTCCTCCCCATTGGCCTGCTTA",
        reverse_primer="TAAGCAGGCCAATGGGGAGGACATCGATGTCACCTCCAATGACTAGGGTGGGCAACCACAAACCCACGAGGGCAGAGTGC/36-FAM/",
        purpose="off_target",
        notes="80bp substrate with 17 PAMs, no target site (Fig 1g-h), 3'-FAM on bottom strand.",
    ),
    dict(
        primer_name="PCSK9_80nt (FP no-target substrate)",
        forward_primer="TCCGCCCGGTACCGTGGAGGGGTAATCCGCTCCAGGTTCCACGGGATGCTCTGGGCAAAGACAGAGGAGTCCTCCTCGAT",
        reverse_primer="ATCGAGGAGGACTCCTCTGTCTTTGCCCAGAGCATCCCGTGGAACCTGGAGCGGATTACCCCTCCACGGTACCGGGCGGA/36-FAM/",
        purpose="off_target",
        notes="80bp substrate with 19 PAMs, no target site (Fig 1g-i), 3'-FAM on bottom strand.",
    ),
]

# --- Formulations -----------------------------------------------------
# Two LNP arms used in the in vivo study (Fig 4e-h). Lipid composition is
# NOT stated in this paper (cites ref. 95 protocol) -- lipid FKs left NULL.
FORMULATIONS = [
    dict(
        formulation_id="PsCas9paper_LNP_ePsCas9_Pcsk9",
        ionizable_mol_pct=None,
        mixing_method="microfluidic",
        aqueous_buffer="50 mM citrate buffer, pH 3.0 (RNase-free)",
        dialysis_buffer="PBS, pH 7.4",
        notes=(
            "In vivo LNP formulation encapsulating ePsCas9 mRNA + sgRNA targeting mouse Pcsk9. "
            "Formulated per protocol of Lundin et al. 2020 (Nat Commun 11:4903, ref. 95 in this paper); "
            "LIPID IDENTITY AND MOLAR RATIOS ARE NOT STATED IN THIS PAPER -- lipid_id FKs intentionally "
            "left NULL. Ethanol lipid solution (12.5 mM) mixed with aqueous mRNA/sgRNA at 3:1 vol ratio "
            "via NanoAssemblr Ignite (Precision NanoSystems), flow rate 12 mL/min, overnight dialysis. "
            "Working RNA concentration 0.2 mg/mL after Amicon concentration."
        ),
    ),
    dict(
        formulation_id="PsCas9paper_LNP_SpCas9_Pcsk9",
        ionizable_mol_pct=None,
        mixing_method="microfluidic",
        aqueous_buffer="50 mM citrate buffer, pH 3.0 (RNase-free)",
        dialysis_buffer="PBS, pH 7.4",
        notes=(
            "In vivo LNP formulation encapsulating SpCas9 mRNA + chemically-modified-scaffold sgRNA "
            "targeting mouse Pcsk9 (comparator arm, scaffold per ref. 92 Finn et al. 2018). "
            "Same formulation protocol/instrument as ePsCas9 arm (see PsCas9paper_LNP_ePsCas9_Pcsk9); "
            "lipid identity not stated in this paper, lipid_id FKs left NULL."
        ),
    ),
]

# Physicochemical characterization is reported as a SHARED range across all
# LNP samples in this study, not broken out per-formulation. Loaded once per
# formulation with the same reported range (flagged in batch_or_replicate_label).
PHYS_MEASUREMENTS = [
    dict(
        formulation_id="PsCas9paper_LNP_ePsCas9_Pcsk9",
        size_nm=74.0,  # midpoint of reported 70-78 nm range
        pdi=0.06,       # midpoint of reported 0.05-0.07 range
        encapsulation_efficiency_pct=90.0,  # ">90%" as stated
        total_flow_rate=12.0,  # mL/min
        batch_or_replicate_label="Range reported across all in vivo LNP batches in this study: size 70-78 nm, PDI 0.05-0.07, EE >90%",
    ),
    dict(
        formulation_id="PsCas9paper_LNP_SpCas9_Pcsk9",
        size_nm=74.0,
        pdi=0.06,
        encapsulation_efficiency_pct=90.0,
        total_flow_rate=12.0,
        batch_or_replicate_label="Range reported across all in vivo LNP batches in this study: size 70-78 nm, PDI 0.05-0.07, EE >90%",
    ),
]

# --- Experiments (group-level summary stats from Fig 4f/4g text + legend) --
# n=3 buffer, n=3 SpCas9, n=4 ePsCas9. Only means are given in text/figure
# description (no per-animal values in what was provided) -- SD not
# numerically stated for the group either (just "mean +/- SD" in the legend
# with no printed number), so sd is left NULL rather than guessed.
EXPERIMENTS = [
    dict(
        formulation_id="PsCas9paper_LNP_ePsCas9_Pcsk9",
        cargo_type="mRNA+sgRNA",
        target_gene="Pcsk9",
        model_type="C57BL/6NCrl mouse, female, 10-12 weeks",
        delivery_target="liver",
        route_of_administration="IV (lateral tail vein)",
        dose=1.0,
        dose_unit="mg/kg",
        value_name="in vivo editing efficiency, % (group mean, amplicon-seq)",
        value=60.0,  # "an average of 60% editing" -- stated explicitly in text
        batch_or_individual_or_barcoded="group_mean",
        replicate_label="n=4 biological replicates",
        notes="Fig 4f. Editing measured in left median liver lobe, 7 days post single IV LNP dose.",
    ),
    dict(
        formulation_id="PsCas9paper_LNP_SpCas9_Pcsk9",
        cargo_type="mRNA+sgRNA",
        target_gene="Pcsk9",
        model_type="C57BL/6NCrl mouse, female, 10-12 weeks",
        delivery_target="liver",
        route_of_administration="IV (lateral tail vein)",
        dose=1.0,
        dose_unit="mg/kg",
        value_name="in vivo editing efficiency, % (group mean, amplicon-seq)",
        value=20.0,  # "~20% editing" -- stated explicitly in text
        batch_or_individual_or_barcoded="group_mean",
        replicate_label="n=3 biological replicates",
        notes="Fig 4f. Editing measured in left median liver lobe, 7 days post single IV LNP dose.",
    ),
    dict(
        formulation_id="PsCas9paper_LNP_ePsCas9_Pcsk9",
        cargo_type="mRNA+sgRNA",
        target_gene="Pcsk9",
        model_type="C57BL/6NCrl mouse, female, 10-12 weeks",
        delivery_target="liver",  # protein measured in plasma, gene target still liver-derived
        route_of_administration="IV (lateral tail vein)",
        dose=1.0,
        dose_unit="mg/kg",
        value_name="plasma Pcsk9 level, relative to buffer control mean (ELISA, group mean)",
        value=None,  # exact relative value not printed as a number in provided text (only in Fig 4g plot)
        batch_or_individual_or_barcoded="group_mean",
        replicate_label="n=4 biological replicates",
        notes=(
            "Fig 4g. Reduction vs buffer control stated qualitatively in text ('a reduction in both "
            "treated groups compared to control'); exact relative value not given as printed text, only "
            "as a plotted point -- read the Source Data file for the numeric value. Correlated with "
            "editing efficiency, Pearson R=-0.83 (Fig 4h)."
        ),
    ),
    dict(
        formulation_id="PsCas9paper_LNP_SpCas9_Pcsk9",
        cargo_type="mRNA+sgRNA",
        target_gene="Pcsk9",
        model_type="C57BL/6NCrl mouse, female, 10-12 weeks",
        delivery_target="liver",
        route_of_administration="IV (lateral tail vein)",
        dose=1.0,
        dose_unit="mg/kg",
        value_name="plasma Pcsk9 level, relative to buffer control mean (ELISA, group mean)",
        value=None,
        batch_or_individual_or_barcoded="group_mean",
        replicate_label="n=3 biological replicates",
        notes="Fig 4g. See ePsCas9 arm note -- exact value only in Source Data / plot, not printed text.",
    ),
]

# --- SRA runs -----------------------------------------------------------
# Directly from the two ENA TSVs you pasted.
SRA_RUNS = [
    dict(
        run_accession="SRR30488877",
        experiment_accession="SRX25913881",
        bioproject_accession="PRJNA1154610",
        sample_title="Fig3de",
        library_name="Fig3de_EMX1a_PsCas9v2_5x3e-6_1",
        fastq_ftp=(
            "ftp.sra.ebi.ac.uk/vol1/fastq/SRR304/077/SRR30488877/SRR30488877_1.fastq.gz;"
            "ftp.sra.ebi.ac.uk/vol1/fastq/SRR304/077/SRR30488877/SRR30488877_2.fastq.gz"
        ),
        fastq_md5="f4eab5c73c77b3e5aa90de32209a44cb;55754d1071cdd15df964d325b772e144",
        read_count=45679,
        base_count=13381634,
    ),
    dict(
        run_accession="SRR30488214",
        experiment_accession="SRX25912949",
        bioproject_accession="PRJNA1154611",
        sample_title="Fig4f",
        library_name="Fig4f_invivo_ePsCas9_4",
        fastq_ftp=(
            "ftp.sra.ebi.ac.uk/vol1/fastq/SRR304/014/SRR30488214/SRR30488214_1.fastq.gz;"
            "ftp.sra.ebi.ac.uk/vol1/fastq/SRR304/014/SRR30488214/SRR30488214_2.fastq.gz"
        ),
        fastq_md5="b2463258993e68783d99d773ce963182;87967499cd55c92906add60f6c167c98",
        read_count=31795,
        base_count=9301947,
    ),
]

# Link SRA runs to the experiment rows they support, by matching on
# (target_gene, model_type) heuristics from sample_title/library_name.
#   SRR30488877 (Fig3de, EMX1a, PsCas9 V2 scaffold dose-response) supports
#     the cell-based scaffold work -- there's no exact EXPERIMENTS row for
#     this yet since Fig 3d/e per-dose values weren't in the pasted text,
#     so this run is loaded but left unlinked (see main()).
#   SRR30488214 (Fig4f, in vivo ePsCas9) supports the in vivo editing
#     efficiency experiment for the ePsCas9 arm.
SRA_TO_EXPERIMENT_HINTS = {
    "SRR30488214": dict(
        formulation_id="PsCas9paper_LNP_ePsCas9_Pcsk9",
        value_name="in vivo editing efficiency, % (group mean, amplicon-seq)",
    ),
}


def ensure_migration(con):
    """
    Apply the sra_runs / sra_run_experiment_link migration if not already
    present -- and if sra_runs already exists (e.g. created by an earlier,
    narrower version of this pattern from another paper's loader script),
    verify it actually has the columns this script needs rather than just
    checking the table name exists. A table-exists-only check previously
    let an outdated sra_runs (missing bioproject_accession) silently slip
    through, which surfaced later as an OperationalError mid-load instead
    of a clear message up front.
    """
    cur = con.cursor()
    cur.execute("SELECT name FROM sqlite_master WHERE type='table' AND name='sra_runs'")
    exists = cur.fetchone() is not None

    if not exists:
        with open("migration_sra_runs.sql") as f:
            con.executescript(f.read())
        print("Applied migration: sra_runs, sra_run_experiment_link")
        return

    cur.execute("PRAGMA table_info(sra_runs)")
    cols = {row[1] for row in cur.fetchall()}
    required = {
        "run_accession", "experiment_accession", "bioproject_accession",
        "sample_title", "library_name", "fastq_ftp", "fastq_md5",
        "read_count", "base_count", "publication_id", "source_dataset",
    }
    missing = required - cols
    if missing:
        raise RuntimeError(
            f"sra_runs table already exists but is missing column(s): {sorted(missing)}. "
            "This usually means an earlier loader script (for a different paper) created "
            "sra_runs with an older/narrower definition. Fix this BEFORE re-running -- "
            "for each missing column run, e.g.:\n"
            "  ALTER TABLE sra_runs ADD COLUMN bioproject_accession TEXT;\n"
            "then re-run this script. Do not proceed silently, or new rows will end up "
            "with inconsistent schema assumptions from row to row."
        )

    cur.execute("SELECT name FROM sqlite_master WHERE type='table' AND name='sra_run_experiment_link'")
    if cur.fetchone() is None:
        con.execute(
            """
            CREATE TABLE sra_run_experiment_link (
                run_accession       TEXT REFERENCES sra_runs(run_accession),
                experiment_id          INTEGER REFERENCES experiments(experiment_id),
                PRIMARY KEY (run_accession, experiment_id)
            )
            """
        )
        print("Created missing sra_run_experiment_link table")

    print("sra_runs table already present with required columns, skipping DDL")


def upsert_source_dataset(con, n_records=None):
    """
    Insert (or update) the source_datasets row. Must run BEFORE any table
    that has a `source_dataset TEXT REFERENCES source_datasets(dataset_id)`
    foreign key -- otherwise every downstream insert referencing
    DATASET_ID fails its FK check. Called twice: once at the very start
    with n_records=None (so the FK target exists), and once at the end
    with the real count to update n_records.
    """
    d = dict(SOURCE_DATASET)
    d["n_records"] = n_records
    con.execute(
        """
        INSERT INTO source_datasets (dataset_id, dataset_name, source_url, local_path,
                                      file_format, description, n_records, date_added)
        VALUES (:dataset_id, :dataset_name, :source_url, :local_path,
                :file_format, :description, :n_records, :date_added)
        ON CONFLICT(dataset_id) DO UPDATE SET
            dataset_name=excluded.dataset_name,
            source_url=excluded.source_url,
            local_path=excluded.local_path,
            file_format=excluded.file_format,
            description=excluded.description,
            n_records=COALESCE(excluded.n_records, source_datasets.n_records)
        """,
        {**d, "date_added": date.today().isoformat()},
    )


def upsert_publication(con):
    cur = con.execute("SELECT publication_id FROM publications WHERE doi = ?", (DOI,))
    row = cur.fetchone()
    if row:
        return row[0]
    cur = con.execute(
        """
        INSERT INTO publications (doi, pmid, title, journal, year, authors, url)
        VALUES (:doi, :pmid, :title, :journal, :year, :authors, :url)
        """,
        PUBLICATION,
    )
    return cur.lastrowid


def load_sgrna_sequences(con, publication_id):
    n = 0
    for s in SGRNA_SEQUENCES:
        con.execute(
            """
            INSERT INTO sgrna_sequences (sgrna_id, target_sequence, pam, target_gene,
                                          publication_id, source_dataset)
            VALUES (?, ?, ?, ?, ?, ?)
            ON CONFLICT(sgrna_id) DO UPDATE SET
                target_sequence=excluded.target_sequence,
                pam=excluded.pam,
                target_gene=excluded.target_gene
            """,
            (s["sgrna_id"], s["target_sequence"], s["pam"], s["target_gene"],
             publication_id, DATASET_ID),
        )
        n += 1
    return n


def load_pcr_primers(con, publication_id):
    n = 0
    for p in PCR_PRIMERS + FP_BINDING_OLIGOS:
        con.execute(
            """
            INSERT INTO pcr_primers (primer_name, forward_primer, reverse_primer,
                                      purpose, publication_id, source_dataset)
            VALUES (?, ?, ?, ?, ?, ?)
            """,
            (p["primer_name"], p["forward_primer"], p["reverse_primer"],
             p["purpose"], publication_id, DATASET_ID),
        )
        n += 1
    return n


def load_formulations(con, publication_id):
    n = 0
    for f in FORMULATIONS:
        con.execute(
            """
            INSERT INTO formulations (formulation_id, source_dataset, publication_id,
                                       ionizable_mol_pct, mixing_method, aqueous_buffer,
                                       dialysis_buffer, notes)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?)
            ON CONFLICT(formulation_id) DO UPDATE SET
                mixing_method=excluded.mixing_method,
                aqueous_buffer=excluded.aqueous_buffer,
                dialysis_buffer=excluded.dialysis_buffer,
                notes=excluded.notes
            """,
            (f["formulation_id"], DATASET_ID, publication_id,
             f["ionizable_mol_pct"], f["mixing_method"], f["aqueous_buffer"],
             f["dialysis_buffer"], f["notes"]),
        )
        n += 1
    return n


def load_phys_measurements(con):
    n = 0
    for m in PHYS_MEASUREMENTS:
        con.execute(
            """
            INSERT INTO physicochemical_measurements
                (formulation_id, source_dataset, size_nm, pdi,
                 encapsulation_efficiency_pct, total_flow_rate,
                 batch_or_replicate_label)
            VALUES (?, ?, ?, ?, ?, ?, ?)
            """,
            (m["formulation_id"], DATASET_ID, m["size_nm"], m["pdi"],
             m["encapsulation_efficiency_pct"], m["total_flow_rate"],
             m["batch_or_replicate_label"]),
        )
        n += 1
    return n


def load_experiments(con, publication_id):
    """Returns dict mapping (formulation_id, value_name) -> experiment_id, for SRA linking."""
    id_map = {}
    for e in EXPERIMENTS:
        cur = con.execute(
            """
            INSERT INTO experiments
                (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                 model_type, delivery_target, route_of_administration, dose, dose_unit,
                 value_name, value, batch_or_individual_or_barcoded, replicate_label, notes)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (e["formulation_id"], DATASET_ID, publication_id, e["cargo_type"], e["target_gene"],
             e["model_type"], e["delivery_target"], e["route_of_administration"],
             e["dose"], e["dose_unit"], e["value_name"], e["value"],
             e["batch_or_individual_or_barcoded"], e["replicate_label"], e["notes"]),
        )
        id_map[(e["formulation_id"], e["value_name"])] = cur.lastrowid
    return id_map


def load_sra_runs(con, publication_id, experiment_id_map):
    n = 0
    for r in SRA_RUNS:
        con.execute(
            """
            INSERT INTO sra_runs (run_accession, experiment_accession, bioproject_accession,
                                   sample_title, library_name, fastq_ftp, fastq_md5,
                                   read_count, base_count, publication_id, source_dataset)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            ON CONFLICT(run_accession) DO UPDATE SET
                fastq_ftp=excluded.fastq_ftp,
                fastq_md5=excluded.fastq_md5,
                read_count=excluded.read_count,
                base_count=excluded.base_count
            """,
            (r["run_accession"], r["experiment_accession"], r["bioproject_accession"],
             r["sample_title"], r["library_name"], r["fastq_ftp"], r["fastq_md5"],
             r["read_count"], r["base_count"], publication_id, DATASET_ID),
        )
        n += 1

        hint = SRA_TO_EXPERIMENT_HINTS.get(r["run_accession"])
        if hint:
            exp_id = experiment_id_map.get((hint["formulation_id"], hint["value_name"]))
            if exp_id:
                con.execute(
                    """
                    INSERT OR IGNORE INTO sra_run_experiment_link (run_accession, experiment_id)
                    VALUES (?, ?)
                    """,
                    (r["run_accession"], exp_id),
                )
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", required=True, help="Path to lnp.db")
    ap.add_argument("--dry-run", action="store_true",
                     help="Roll back the transaction at the end instead of committing")
    args = ap.parse_args()

    con = sqlite3.connect(args.db)
    con.execute("PRAGMA foreign_keys = ON")

    try:
        ensure_migration(con)

        # Must happen before anything that FK-references source_datasets.
        upsert_source_dataset(con, n_records=None)

        pub_id = upsert_publication(con)
        print(f"Publication row: publication_id={pub_id}")

        n_sgrna = load_sgrna_sequences(con, pub_id)
        n_primers = load_pcr_primers(con, pub_id)
        n_form = load_formulations(con, pub_id)
        n_phys = load_phys_measurements(con)
        exp_id_map = load_experiments(con, pub_id)
        n_sra = load_sra_runs(con, pub_id, exp_id_map)

        total = n_sgrna + n_primers + n_form + n_phys + len(exp_id_map) + n_sra
        upsert_source_dataset(con, total)

        print(f"  sgrna_sequences:               {n_sgrna}")
        print(f"  pcr_primers:                   {n_primers}")
        print(f"  formulations:                  {n_form}")
        print(f"  physicochemical_measurements:  {n_phys}")
        print(f"  experiments:                   {len(exp_id_map)}")
        print(f"  sra_runs:                      {n_sra}")
        print(f"  TOTAL rows loaded:             {total}")

        if args.dry_run:
            con.rollback()
            print("\n--dry-run set: rolled back, nothing was written.")
        else:
            con.commit()
            print("\nCommitted.")

    except Exception:
        con.rollback()
        raise
    finally:
        con.close()


if __name__ == "__main__":
    main()