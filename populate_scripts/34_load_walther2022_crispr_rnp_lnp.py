#!/usr/bin/env python3
"""
load_walther2022_crispr_rnp_lnp.py

Loads data extracted from:

    Walther J, Wilbie D, Tissingh VSJ, Oktem M, van der Veen H, Lou B,
    Mastrobattista E (2022).
    "Impact of Formulation Conditions on Lipid Nanoparticle Characteristics
    and Functional Delivery of CRISPR RNP for Gene Knock-Out and Correction."
    Pharmaceutics 14(1):213. https://doi.org/10.3390/pharmaceutics14010213
    (+ its Supplementary Materials PDF, 20 pages)

into your unified LNP SQLite database (lnp.db), using the same schema and
ownership-aware upsert pattern as the Im2024 and Lu2025 loader scripts
(see those files' docstrings for the full rationale -- this one follows
the identical template).

WHAT THIS SCRIPT DOES
----------------------
1. Applies the full CREATE TABLE ... IF NOT EXISTS schema (safe against a
   fresh or an existing lnp.db).
2. Deletes any rows previously tagged with this dataset's id (idempotent
   re-runs), EXCEPT lipids and source_datasets, which are upserted in
   place for the same cross-dataset-sharing reasons documented in the
   other two scripts (lipids here -- DOPE, cholesterol, DOTAP -- are
   very likely to already exist, owned by the Lu2025 dataset).
3. Inserts: 1 source_datasets row, 1 publications row, 5 lipids,
   48 formulations (16 LNP-RNP + 2 dedicated complexation-assay
   formulations + 30 LNP-RNP-HDR), 5 physicochemical_measurements,
   53 experiments, 2 sgrna_sequences, 3 pcr_primers.

DATA PROVENANCE / CONFIDENCE NOTES (read before trusting exact numbers)
-------------------------------------------------------------------------
Both the 18-page main-text PDF and the 20-page Supplementary Materials
PDF were read in full (all pages, including every figure image) -- this
is NOT a secondary/abstract-only extraction.

* HIGH confidence (printed numbers, read directly from text, tables, or
  figure panels where the value is printed as text on the panel, not
  estimated from a bar height):
    - All lipid identities, the fixed 35:16:46.5:2.5 (C12-200:DOPE:
      Chol:PEG-DMG) molar ratio, and the four DOTAP mol% levels tested
      (0, 0.25, 2, 5) and all four complexation buffers (Methods 2.2).
    - Table S1 (sgRNA spacer sequences), Table S2 (PCR primers).
    - EC50 values and r^2 for gene knock-out dose-response, both LNP-RNP
      (HEPES, 0% vs 5% DOTAP, and the ProDeliverIN positive control;
      Results 3.3, page 11) and LNP-RNP-HDR (water vs HEPES; Results
      3.5, page 13).
    - The single named "best formulation" result: LNP-RNP-HDR in water,
      0.25 mol% DOTAP, 1:2 RNP:HDR-template molar ratio -> 11.4% gene
      correction, 59.6% gene knock-out at 7.7 nM RNP (Results 3.5, page
      13, first paragraph), and the dose-escalation endpoint of 19.2%
      gene correction at 15 nM RNP with ~95% cell viability (Results
      3.5, page 13, last paragraph).
    - Figure 5B: a heatmap with the relative gene-correction-ratio %
      value printed as text inside every one of its 30 cells (5 RNP:HDR
      ratios x 3 DOTAP% x 2 buffers). All 30 values below are transcribed
      directly from those printed numbers.
    - Figure S7E and Figure S8B: small numeric tables (not bar charts)
      giving SpCas9 and sgRNA complexation efficiencies (%) for the
      HEPES and H2O LNP-RNP formulations at 5 mol% DOTAP.
    - Figures S14/S15/S16 ("raw TIDE data"): each panel prints a "total
      eff. = X %" text label -- these are the 11 TIDE total-gene-editing
      values below (4 buffers, DOTAP 0/0.25/2/5% for HEPES/H2O, 5% only
      for citrate/PBS, plus the ProDeliverIN positive control).
    - The ~1000 nm / PDI ~0.8 aggregation outlier for LNP-RNP [H2O] +
      5% DOTAP is explicitly stated as an approximate figure in the
      running text (Results 3.2, page 8): "(~1000 nm, PDI 0.8)".
    - SpCas9 storage stability: "did not differ significantly from the
      positive commercial control" over 1 year, ~160 kDa band, in-house
      production protocol validated (Results 3.1 / Fig. 1 / Fig. S3).

* NOT included (bar-chart-only values with no printed number on the
  panel, or figures where only qualitative trends are stated in text):
    - Figure 2B/C: the full 16-condition (buffer x DOTAP%) size/PDI/zeta
      grid -- only the H2O+5%DOTAP aggregation outlier has a text-stated
      approximate number; the other 15 bars are not digitized here.
    - Figure 3A/C: gene knock-out % by confocal image analysis (bar
      chart, no printed values) and Figure S12C (image analysis vs flow
      cytometry comparison, bar chart, no printed values).
    - Figure 4A/B: LNP-RNP-HDR size/PDI/zeta vs RNP:HDR-template ratio
      (bar chart, no printed values; text only says "similar to LNP-RNP,
      except the 1:1 ratio had a higher PDI").
    - Figure 5A: the underlying (non-heatmap) gene-knocked-out-population%
      and gene-corrected-population% bar charts behind the Fig. 5B
      heatmap -- no printed values, only the ratio-of-outcomes heatmap
      (5B) has printed numbers.
    - Figure S20: additional DOTAP levels (0, 0.5, 1%) for the
      LNP-RNP-HDR screen in HEPES -- bar chart, no printed values, so
      those extra DOTAP%/formulations were not created at all (only the
      0.25/2/5% levels that Figure 5B gives printed numbers for).
    - Figures S9, S10, S11, S17, S18, S19, S21: supporting method/QC
      figures (gating strategies, statistical-model diagnostics, AF4
      traces) with no additional printed numeric formulation results
      beyond what's captured above.

* Lipid SMILES:
    - C12-200 (the ionizable lipid): the paper gives a full IUPAC-style
      name in Methods 2.1 ("1,1'-((2-(4-(2-((2-(bis(2-hydroxydodecyl)
      amino)ethyl)(2-hydroxydodecyl)amino)ethyl)piperazin-1-yl)ethyl)
      azanediyl)bis(dodecan-2-ol)"). The SMILES below was built by
      mechanically parsing that name substituent-by-substituent (a
      piperazine core bearing 3 exocyclic tertiary amines carrying a
      total of 5 "2-hydroxydodecyl" tails) and validated with RDKit:
      formula C70H145N5O5, MW 1136.96 g/mol, which matches the published
      MW for C12-200 (Love et al. 2010 PNAS, ref. [25] of this paper).
      HIGH confidence, but it's a from-name derivation, not a copy of a
      vendor/PubChem SMILES string -- worth a spot-check if this lipid
      matters for downstream QSAR/ML work.
    - DOPE, cholesterol, DOTAP: reused verbatim (same SMILES strings) from
      the Lu2025 loader script, so canonical_smiles matching will dedupe
      these against that dataset's rows rather than creating near-
      duplicates that only differ by whitespace/atom order.
    - PEG-DMG (DMG-PEG2000): reuses the dmg_peg2000_smiles() helper
      (racemic backbone, no stereocenter) from the Im2024/Lu2025 scripts,
      consistent with this paper's own name for it: "1,2-dimyristoyl-
      rac-glycero-3-methoxypolyethylene glycol-2000".

* DATA-PROVENANCE CAVEAT WORTH YOUR ATTENTION: the paper states the base
  4-lipid molar ratio as "35:16:46.5:2.5:variable" for
  C12-200:DOPE:cholesterol:PEG-DMG:DOTAP, i.e. the first four numbers
  already sum to 100. It never states whether the 35:16:46.5:2.5 ratio
  is renormalized when DOTAP is added (so total mol% stays 100) or
  whether DOTAP is simply added on top (making the true total
  100+DOTAP%). I stored the numbers exactly as printed (ionizable=35,
  helper=16, sterol=46.5, peg=2.5, fifth_component=variable DOTAP%)
  without renormalizing -- if your downstream analysis needs mol% to
  sum to exactly 100, you'll want to decide how to handle this yourself.

* Table S3 (86 bp ssDNA HDR template sequence for the EGFP->BFP gene
  correction assay) is NOT loaded -- your schema has no table for a
  standalone HDR/repair-template DNA sequence (sgrna_sequences is
  RNA-guide-specific, pcr_primers is F/R-primer-pair-specific). For your
  reference, the sequence (from Table S3) is:
    CAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGAGCCACGGCGTGCAGTGCTTC
    AGCCGCTACCCCGACCACATGAAGC
  Let me know if you'd like a new table added to the schema for this.

* Table S1 layout note: the extracted table image renders the two 20nt
  spacer sequences somewhat ambiguously relative to their "Target"
  labels (a PDF-table-to-image rendering quirk, not a data question).
  I've assigned them by matching each sequence to the construct it
  biologically must target (Stoplight = mCherry->EGFP frameshift locus;
  EGFP = EGFP->BFP point-mutation HDR locus), which is internally
  consistent with the rest of the paper (2 reporter systems, 2 sgRNAs).
  HIGH confidence on the sequences themselves (clean table text), MEDIUM
  confidence on the row assignment -- worth a quick visual spot-check of
  Table S1 in the supplementary PDF if the sgRNA-to-target mapping
  matters for your use case.

Usage:
    python3 load_walther2022_crispr_rnp_lnp.py --db /home/em3g20/lnp/lnp.db
"""

import argparse
import sqlite3
import sys

DATASET_ID = "walther2022_crispr_rnp_lnp"
PUB_DOI = "10.3390/pharmaceutics14010213"

# ---------------------------------------------------------------------
# Full schema (identical to the Im2024/Lu2025 loaders -- verbatim,
# all IF NOT EXISTS / CREATE TABLE so this is safe against a fresh or
# an existing lnp.db)
# ---------------------------------------------------------------------
SCHEMA_SQL = r"""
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
CREATE INDEX IF NOT EXISTS idx_lipids_class ON lipids(lipid_class);
CREATE INDEX IF NOT EXISTS idx_lipids_inchikey ON lipids(inchi_key);

CREATE TABLE IF NOT EXISTS lipid_structure_files (
    file_id              INTEGER PRIMARY KEY AUTOINCREMENT,
    lipid_id              INTEGER REFERENCES lipids(lipid_id),
    formulation_id          TEXT,
    file_type                TEXT,
    local_path                 TEXT NOT NULL,
    generated_by                 TEXT,
    source_dataset                  TEXT REFERENCES source_datasets(dataset_id)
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
CREATE INDEX IF NOT EXISTS idx_form_ionizable ON formulations(ionizable_lipid_id);
CREATE INDEX IF NOT EXISTS idx_form_pub ON formulations(publication_id);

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
CREATE INDEX IF NOT EXISTS idx_phys_formulation ON physicochemical_measurements(formulation_id);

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
CREATE INDEX IF NOT EXISTS idx_exp_formulation ON experiments(formulation_id);
CREATE INDEX IF NOT EXISTS idx_exp_target ON experiments(delivery_target);

CREATE TABLE IF NOT EXISTS lipid_descriptors_agile (
    lipid_id              INTEGER PRIMARY KEY REFERENCES lipids(lipid_id),
    expt_hela                REAL,
    expt_raw                   REAL,
    descriptors_json              TEXT
);

CREATE TABLE IF NOT EXISTS saxs_datasets (
    saxs_dataset_id        TEXT PRIMARY KEY,
    dataset_title              TEXT,
    formulation_id                TEXT REFERENCES formulations(formulation_id),
    experimenter                    TEXT,
    experiment_type                   TEXT,
    local_dir                           TEXT
);

CREATE TABLE IF NOT EXISTS saxs_measurements (
    saxs_dataset_id         TEXT REFERENCES saxs_datasets(saxs_dataset_id),
    sample_file                 TEXT,
    sample_name                    TEXT,
    q                                 REAL,
    intensity                          REAL,
    error                                REAL
);
CREATE INDEX IF NOT EXISTS idx_saxs_dataset ON saxs_measurements(saxs_dataset_id, sample_name);

CREATE TABLE IF NOT EXISTS formulation_crossref (
    formulation_id_a       TEXT REFERENCES formulations(formulation_id),
    formulation_id_b          TEXT REFERENCES formulations(formulation_id),
    match_confidence            TEXT,
    notes                          TEXT,
    PRIMARY KEY (formulation_id_a, formulation_id_b)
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
CREATE INDEX IF NOT EXISTS idx_sgrna_target_gene ON sgrna_sequences(target_gene);
CREATE INDEX IF NOT EXISTS idx_primer_name ON pcr_primers(primer_name);

CREATE TABLE IF NOT EXISTS sra_runs (
    run_accession        TEXT PRIMARY KEY,
    experiment_accession   TEXT,
    bioproject_accession     TEXT,
    sample_title                TEXT,
    library_name                   TEXT,
    fastq_ftp                        TEXT,
    fastq_md5                          TEXT,
    read_count                           INTEGER,
    base_count                             INTEGER,
    publication_id                           INTEGER REFERENCES publications(publication_id),
    source_dataset                             TEXT REFERENCES source_datasets(dataset_id)
);
CREATE INDEX IF NOT EXISTS idx_sra_bioproject ON sra_runs(bioproject_accession);

CREATE TABLE IF NOT EXISTS sra_run_experiment_link (
    run_accession       TEXT REFERENCES sra_runs(run_accession),
    experiment_id          INTEGER REFERENCES experiments(experiment_id),
    PRIMARY KEY (run_accession, experiment_id)
);
"""

# ---------------------------------------------------------------------
# Helper: build an approximate DMG-PEG2000 SMILES (polydisperse polymer;
# n=45 ethylene-oxide repeats ~ average MW 2000 for the PEG portion).
# Racemic ("rac-glycero") backbone -- no stereocenter marker -- matching
# this paper's own name for it ("1,2-dimyristoyl-rac-glycero-3-
# methoxypolyethylene glycol-2000"). Identical helper to the
# Im2024/Lu2025 loader scripts.
# ---------------------------------------------------------------------
def dmg_peg2000_smiles(n=45):
    return (
        "CCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCCCCCCCC)O"
        + "CC" * n
        + "OC"
    )


# ---------------------------------------------------------------------
# DATA: source dataset / publication
# ---------------------------------------------------------------------
SOURCE_DATASET = dict(
    dataset_id=DATASET_ID,
    dataset_name="Walther et al. 2022 - Formulation conditions for LNP delivery of CRISPR/Cas9 RNP",
    source_url="https://doi.org/10.3390/pharmaceutics14010213",
    local_path="/home/em3g20/lnp/data/walther2022_crispr_rnp/",
    file_format="pdf (main text, 18 pp.) + pdf (supplementary materials, 20 pp.); both read in full",
    description=(
        "Pharmaceutics 2022, 14(1), 213. Formulation screening of LNP "
        "encapsulating pre-assembled SpCas9 RNP (+/- ssDNA HDR template) "
        "using the ionizable lipidoid C12-200: buffer during RNP/lipid "
        "complexation (citrate, PBS, HEPES, nuclease-free water) and "
        "DOTAP mol% were varied, and gene knock-out (HEK293T Stoplight "
        "reporter) / gene correction (HEK293T EGFP->BFP reporter) "
        "efficiencies were measured, along with plasma stability (AF4) "
        "and RNP/sgRNA complexation efficiency (HPLC / RiboGreen)."
    ),
)

PUBLICATION = dict(
    doi=PUB_DOI,
    pmid=None,
    title=(
        "Impact of Formulation Conditions on Lipid Nanoparticle Characteristics "
        "and Functional Delivery of CRISPR RNP for Gene Knock-Out and Correction"
    ),
    journal="Pharmaceutics",
    year=2022,
    authors="Walther J, Wilbie D, Tissingh VSJ, Oktem M, van der Veen H, Lou B, Mastrobattista E",
    url="https://doi.org/10.3390/pharmaceutics14010213",
)

# ---------------------------------------------------------------------
# DATA: lipids
# ---------------------------------------------------------------------
LIPIDS = [
    dict(
        common_name="C12-200", lipid_code="C12-200", lipid_class="ionizable",
        smiles=(
            "N(CC(O)CCCCCCCCCC)(CC(O)CCCCCCCCCC)CCN1CCN(CCN(CC(O)CCCCCCCCCC)"
            "CCN(CC(O)CCCCCCCCCC)CC(O)CCCCCCCCCC)CC1"
        ),
        note=(
            "Ionizable lipidoid; SMILES mechanically derived from the paper's "
            "own IUPAC name (Methods 2.1) and validated with RDKit "
            "(C70H145N5O5, MW 1136.96 -- matches the published C12-200 MW). "
            "35 mol% of the fixed 4-lipid base ratio."
        ),
    ),
    dict(
        common_name="DOPE", lipid_code="DOPE", lipid_class="helper",
        smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OC[C@H](COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC",
        note=(
            "1,2-dioleoyl-sn-glycero-3-phosphoethanolamine (named supplier: "
            "Lipoid). Same SMILES as used for DOPE in the Lu2025 loader, so "
            "it dedupes against that dataset's row. 16 mol% of the base ratio."
        ),
    ),
    dict(
        common_name="Cholesterol", lipid_code="Chol", lipid_class="sterol",
        smiles="CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
        note=(
            "Same SMILES as used for cholesterol in the Lu2025 loader, so it "
            "dedupes against that dataset's row (and likely also against "
            "whatever other datasets already share it in your db, e.g. "
            "im2024_crispr_cas9_lnp). 46.5 mol% of the base ratio."
        ),
    ),
    dict(
        common_name="PEG-DMG (DMG-PEG2000)", lipid_code="PEG-DMG", lipid_class="peg",
        smiles=dmg_peg2000_smiles(45),
        note=(
            "1,2-dimyristoyl-rac-glycero-3-methoxypolyethylene glycol-2000 "
            "(named supplier: Sigma-Aldrich). Approximate/representative PEG "
            "chain length (n=45 repeats, ~MW 2000 for the PEG portion); "
            "racemic backbone per the paper's own name for it. 2.5 mol% of "
            "the base ratio."
        ),
    ),
    dict(
        common_name="DOTAP", lipid_code="DOTAP", lipid_class="cationic",
        smiles="CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)[N+](C)(C)C",
        note=(
            "1,2-dioleoyl-3-trimethylammonium-propane (named supplier: "
            "Merck). Same SMILES as used for DOTAP in the Im2024 and Lu2025 "
            "loaders, so it dedupes against those datasets' rows. The "
            "'variable' 5th component: 0, 0.25, 2 or 5 mol% depending on "
            "formulation -- see the formulation-level fifth_component_mol_pct."
        ),
    ),
]

# ---------------------------------------------------------------------
# DATA: formulations
# ---------------------------------------------------------------------
# Group A: LNP-RNP (gene knock-out screen) -- 4 complexation buffers x
# 4 DOTAP mol% levels = 16 formulations (Methods 2.2; Figs. 2, 3; Figs.
# S9-S17).
_BUFFERS_A = [
    ("citrate", "100 mM citrate buffer, pH 4.0"),
    ("PBS", "Dulbecco's PBS (DPBS), pH 7.4"),
    ("HEPES", "50 mM HEPES buffer, pH 7.4"),
    ("H2O", "nuclease-free water"),
]
_DOTAP_PCTS = [0, 0.25, 2, 5]

FORMULATIONS = []
for _buf_code, _buf_desc in _BUFFERS_A:
    for _dotap in _DOTAP_PCTS:
        fid = f"Walther2022_RNP_{_buf_code}_DOTAP{_dotap}"
        note = (
            "LNP-RNP (gene knock-out only, no HDR template). RNP:total-lipid "
            "= 1:40 (w/w); RNP and lipids mixed 3:1 (vol) and incubated 15 "
            "min RT, then diluted 4x with PBS to 76.9 nM final RNP (Methods "
            "2.2, Table S4). Base lipid ratio (C12-200:DOPE:Chol:PEG-DMG) = "
            "35:16:46.5:2.5 mol%, with DOTAP added at the mol% shown here "
            "(see script docstring for the renormalization caveat)."
        )
        if _buf_code == "H2O" and _dotap == 5:
            note += (
                " NOTE: this specific formulation was flagged in the text as "
                "colloidally unstable/aggregating (~1000 nm, PDI ~0.8; "
                "Results 3.2) -- see the physicochemical_measurements row."
            )
        FORMULATIONS.append(dict(
            formulation_id=fid,
            ionizable="C12-200", helper="DOPE", peg="PEG-DMG", sterol="Chol",
            fifth_component="DOTAP",
            ionizable_mol_pct=35, helper_mol_pct=16, sterol_mol_pct=46.5,
            peg_mol_pct=2.5, fifth_component_mol_pct=_dotap,
            mixing_method="pipette mixing, RNP:lipid 3:1 (v/v), 15 min RT, then 4x dilution with PBS",
            aqueous_buffer=_buf_desc,
            notes=note,
        ))

# Two dedicated formulations for the Fig. S7E/S8B complexation-efficiency
# assays, which used a DIFFERENT RNP:total-lipid weight ratio (1:50, per
# the Fig. S9 caption) than the main LNP-RNP screening series above
# (1:40) -- kept as separate formulation rows rather than reusing the
# Group A ids, so the two ratios are never conflated.
for _buf_code, _buf_desc in [("HEPES", "50 mM HEPES buffer, pH 7.4"), ("H2O", "nuclease-free water")]:
    FORMULATIONS.append(dict(
        formulation_id=f"Walther2022_RNP_{_buf_code}_DOTAP5_complexationassay",
        ionizable="C12-200", helper="DOPE", peg="PEG-DMG", sterol="Chol",
        fifth_component="DOTAP",
        ionizable_mol_pct=35, helper_mol_pct=16, sterol_mol_pct=46.5,
        peg_mol_pct=2.5, fifth_component_mol_pct=5,
        mixing_method="pipette mixing, RNP:lipid 3:1 (v/v), 15 min RT",
        aqueous_buffer=_buf_desc,
        notes=(
            "Same lipid composition as the Walther2022_RNP_" + _buf_code + "_DOTAP5 "
            "formulation, but formulated at RNP:total-lipid = 1:50 (w/w) "
            "specifically for the SpCas9/sgRNA complexation-efficiency assays "
            "(Fig. S7E, Fig. S8B, Fig. S9) -- NOT the same physical batch/ratio "
            "as the 1:40 (w/w) main screening series. Kept as a separate "
            "formulation row for that reason."
        ),
    ))

# Group B: LNP-RNP-HDR (gene correction screen) -- 2 buffers (H2O, HEPES)
# x 3 DOTAP mol% (0.25, 2, 5 -- the levels with printed Fig. 5B heatmap
# values) x 5 RNP:HDR-template molar ratios = 30 formulations.
_BUFFERS_B = [("H2O", "nuclease-free water"), ("HEPES", "50 mM HEPES buffer, pH 7.4")]
_HDR_DOTAP_PCTS = [0.25, 2, 5]
_HDR_RATIOS = ["1to2", "1to3.8", "1to5", "1to10", "1to20"]
_HDR_RATIO_LABELS = {"1to2": "1:2", "1to3.8": "1:3.8", "1to5": "1:5", "1to10": "1:10", "1to20": "1:20"}

for _buf_code, _buf_desc in _BUFFERS_B:
    for _dotap in _HDR_DOTAP_PCTS:
        for _ratio in _HDR_RATIOS:
            fid = f"Walther2022_RNPHDR_{_buf_code}_DOTAP{_dotap}_ratio{_ratio}"
            note = (
                "LNP-RNP-HDR (gene correction, RNP + single-stranded DNA HDR "
                f"template co-complexed at a {_HDR_RATIO_LABELS[_ratio]} molar "
                "ratio of RNP:HDR-template, added to the RNP complex prior to "
                "lipid mixing; Methods 2.2, 2nd paragraph). Base lipid ratio "
                "(C12-200:DOPE:Chol:PEG-DMG) = 35:16:46.5:2.5 mol%, DOTAP at "
                "the mol% shown here."
            )
            if _buf_code == "H2O" and _dotap == 0.25 and _ratio == "1to2":
                note += (
                    " *** This is the paper's named best-performing LNP-RNP-HDR "
                    "formulation (Results 3.5): 11.4% gene correction, 59.6% "
                    "gene knock-out at 7.7 nM RNP, and 19.2% gene correction at "
                    "15 nM RNP (dose-escalation endpoint, ~95% cell viability). "
                    "See the corresponding experiments rows."
                )
            if _buf_code == "HEPES" and _dotap == 0.25 and _ratio == "1to2":
                note += (
                    " This is the HEPES-buffer counterpart used in the same "
                    "dose-escalation study (Fig. 5C/D) -- performed less well "
                    "than the water version but included for the EC50 comparison."
                )
            FORMULATIONS.append(dict(
                formulation_id=fid,
                ionizable="C12-200", helper="DOPE", peg="PEG-DMG", sterol="Chol",
                fifth_component="DOTAP",
                ionizable_mol_pct=35, helper_mol_pct=16, sterol_mol_pct=46.5,
                peg_mol_pct=2.5, fifth_component_mol_pct=_dotap,
                mixing_method="pipette mixing, RNP:lipid 3:1 (v/v), 15 min RT, then 4x dilution with PBS",
                aqueous_buffer=_buf_desc,
                notes=note,
            ))

LEAD_HDR_H2O = "Walther2022_RNPHDR_H2O_DOTAP0.25_ratio1to2"
LEAD_HDR_HEPES = "Walther2022_RNPHDR_HEPES_DOTAP0.25_ratio1to2"

# ---------------------------------------------------------------------
# DATA: physicochemical_measurements
# ---------------------------------------------------------------------
PHYS_MEASUREMENTS = [
    dict(
        formulation_id="Walther2022_RNP_H2O_DOTAP5",
        size_nm=1000, pdi=0.8,
        batch_or_replicate_label=(
            "Approximate values as stated in running text (Results 3.2, page "
            "8: '~1000 nm, PDI 0.8'), not a precisely printed table/figure "
            "value -- the LNP-RNP formulated in nuclease-free water with 5 "
            "mol% DOTAP was noted as colloidally unstable/aggregating."
        ),
    ),
    dict(
        formulation_id="Walther2022_RNP_H2O_DOTAP2",
        size_nm=None, pdi=None,
        batch_or_replicate_label=(
            "Qualitative only, no exact number printed: the same sentence "
            "that gives the H2O+5%DOTAP outlier (~1000 nm, PDI 0.8) also "
            "states 'A larger polydispersity index was additionally "
            "determined for LNP-RNP formulated in nuclease-free water with "
            "DOTAP 2 mole%' (Results 3.2, page 8) -- i.e. this formulation "
            "also had an elevated PDI relative to the rest of the 16-condition "
            "grid, but no numeric value is given for it."
        ),
    ),
    dict(
        formulation_id="Walther2022_RNP_HEPES_DOTAP5_complexationassay",
        encapsulation_efficiency_pct=63.7,
        batch_or_replicate_label=(
            "SpCas9 protein complexation efficiency (dialysis + reversed-"
            "phase HPLC quantification; Fig. S7E). [SpCas9] dialyzed = "
            "104.82 nM vs non-dialyzed 164.54 nM."
        ),
    ),
    dict(
        formulation_id="Walther2022_RNP_H2O_DOTAP5_complexationassay",
        encapsulation_efficiency_pct=73.2,
        batch_or_replicate_label=(
            "SpCas9 protein complexation efficiency (dialysis + reversed-"
            "phase HPLC quantification; Fig. S7E). [SpCas9] dialyzed = "
            "119.6 nM vs non-dialyzed 163.57 nM."
        ),
    ),
    dict(
        formulation_id="Walther2022_RNP_HEPES_DOTAP5_complexationassay",
        encapsulation_efficiency_pct=68.6,
        batch_or_replicate_label=(
            "sgRNA complexation efficiency (Quant-iT RiboGreen RNA assay; "
            "Fig. S8B). [gRNA] without Triton X-100 = 2.08 ug/mL vs with "
            "Triton X-100 = 3.03 ug/mL."
        ),
    ),
    dict(
        formulation_id="Walther2022_RNP_H2O_DOTAP5_complexationassay",
        encapsulation_efficiency_pct=63.06,
        batch_or_replicate_label=(
            "sgRNA complexation efficiency (Quant-iT RiboGreen RNA assay; "
            "Fig. S8B). [gRNA] without Triton X-100 = 1.93 ug/mL vs with "
            "Triton X-100 = 3.14 ug/mL."
        ),
    ),
]

# ---------------------------------------------------------------------
# DATA: experiments
# ---------------------------------------------------------------------
EXPERIMENTS = []

_STOPLIGHT_MODEL = "HEK293T Stoplight reporter cells (constitutive mCherry, +1/+2 frameshift -> EGFP upon editing)"
_EGFP_BFP_MODEL = "HEK293T-EGFP reporter cells (EGFP->BFP point mutation via HDR)"

# --- TIDE total gene-editing efficiency (%), 11 conditions with printed
# "total eff. = X %" labels on Figs. S14/S15/S16. All at the standard
# 7.7 nM RNP concentration used throughout the buffer/DOTAP screen (same
# samples as Fig. 3C per the Fig. S13 caption). ---
_TIDE_HEPES = {0: 23.5, 0.25: 13.6, 2: 8.3, 5: 24.3}
_TIDE_H2O = {0: 33.9, 0.25: 26.0, 2: 8.7, 5: 16.6}
for _dotap, _val in _TIDE_HEPES.items():
    EXPERIMENTS.append(dict(
        formulation_id=f"Walther2022_RNP_HEPES_DOTAP{_dotap}",
        cargo_type="RNP", target_gene="Stoplight construct (mCherry->EGFP frameshift locus)",
        model_type=_STOPLIGHT_MODEL, delivery_target="in vitro cell culture",
        dose=7.7, dose_unit="nM RNP",
        value_name="total gene editing efficiency (%), TIDE (Sanger trace decomposition)",
        value=_val, notes="Fig. S14 (HEPES buffer), printed 'total eff.' label.",
    ))
for _dotap, _val in _TIDE_H2O.items():
    EXPERIMENTS.append(dict(
        formulation_id=f"Walther2022_RNP_H2O_DOTAP{_dotap}",
        cargo_type="RNP", target_gene="Stoplight construct (mCherry->EGFP frameshift locus)",
        model_type=_STOPLIGHT_MODEL, delivery_target="in vitro cell culture",
        dose=7.7, dose_unit="nM RNP",
        value_name="total gene editing efficiency (%), TIDE (Sanger trace decomposition)",
        value=_val, notes="Fig. S15 (nuclease-free water), printed 'total eff.' label.",
    ))
EXPERIMENTS.append(dict(
    formulation_id="Walther2022_RNP_citrate_DOTAP5",
    cargo_type="RNP", target_gene="Stoplight construct (mCherry->EGFP frameshift locus)",
    model_type=_STOPLIGHT_MODEL, delivery_target="in vitro cell culture",
    dose=7.7, dose_unit="nM RNP",
    value_name="total gene editing efficiency (%), TIDE (Sanger trace decomposition)",
    value=1.8, notes="Fig. S16 (citrate buffer, 5 mol% DOTAP), printed 'total eff.' label.",
))
EXPERIMENTS.append(dict(
    formulation_id="Walther2022_RNP_PBS_DOTAP5",
    cargo_type="RNP", target_gene="Stoplight construct (mCherry->EGFP frameshift locus)",
    model_type=_STOPLIGHT_MODEL, delivery_target="in vitro cell culture",
    dose=7.7, dose_unit="nM RNP",
    value_name="total gene editing efficiency (%), TIDE (Sanger trace decomposition)",
    value=1.3, notes="Fig. S16 (PBS buffer, 5 mol% DOTAP), printed 'total eff.' label.",
))
EXPERIMENTS.append(dict(
    formulation_id=None,
    cargo_type="RNP", target_gene="Stoplight construct (mCherry->EGFP frameshift locus)",
    model_type=_STOPLIGHT_MODEL, delivery_target="in vitro cell culture",
    dose=7.7, dose_unit="nM RNP",
    value_name="total gene editing efficiency (%), TIDE (Sanger trace decomposition)",
    value=27.1,
    batch_or_individual_or_barcoded="ProDeliverIN RNP (commercial transfection reagent, positive control)",
    notes="Fig. S16, printed 'total eff.' label. Not an LNP formulation -- no formulation_id.",
))

# --- Gene knock-out dose-response EC50 (HEPES buffer, Fig. 3D) ---
EXPERIMENTS.append(dict(
    formulation_id="Walther2022_RNP_HEPES_DOTAP0",
    cargo_type="RNP", target_gene="Stoplight construct (mCherry->EGFP frameshift locus)",
    model_type=_STOPLIGHT_MODEL, delivery_target="in vitro cell culture",
    value_name="EC50 for dose-dependent gene knock-out (%EGFP+ by image analysis), agonist-vs-response fit",
    value=0.8, dose_unit="nM RNP (EC50)",
    notes="Fig. 3D / Results 3.3, page 11. r^2 = 0.98.",
))
EXPERIMENTS.append(dict(
    formulation_id="Walther2022_RNP_HEPES_DOTAP5",
    cargo_type="RNP", target_gene="Stoplight construct (mCherry->EGFP frameshift locus)",
    model_type=_STOPLIGHT_MODEL, delivery_target="in vitro cell culture",
    value_name="EC50 for dose-dependent gene knock-out (%EGFP+ by image analysis), agonist-vs-response fit",
    value=0.2, dose_unit="nM RNP (EC50)",
    notes="Fig. 3D / Results 3.3, page 11. r^2 = 0.99. Best-performing LNP-RNP condition overall (up to 80% gene knock-out).",
))
EXPERIMENTS.append(dict(
    formulation_id=None,
    cargo_type="RNP", target_gene="Stoplight construct (mCherry->EGFP frameshift locus)",
    model_type=_STOPLIGHT_MODEL, delivery_target="in vitro cell culture",
    value_name="EC50 for dose-dependent gene knock-out (%EGFP+ by image analysis), agonist-vs-response fit",
    value=1.0, dose_unit="nM RNP (EC50)",
    batch_or_individual_or_barcoded="ProDeliverIN RNP (commercial transfection reagent, positive control)",
    notes="Fig. 3D / Results 3.3, page 11. r^2 = 0.93. Not an LNP formulation -- no formulation_id.",
))

# --- Named best LNP-RNP-HDR formulation result (Results 3.5, page 13) ---
EXPERIMENTS.append(dict(
    formulation_id=LEAD_HDR_H2O,
    cargo_type="RNP + ssDNA HDR template", target_gene="EGFP construct (EGFP->BFP point-mutation HDR locus)",
    model_type=_EGFP_BFP_MODEL, delivery_target="in vitro cell culture",
    dose=7.7, dose_unit="nM RNP",
    value_name="gene corrected population (%), flow cytometry (BFP+ gain)",
    value=11.4,
    notes="Results 3.5, page 13, 1st paragraph. Highest gene correction efficacy of the whole screen.",
))
EXPERIMENTS.append(dict(
    formulation_id=LEAD_HDR_H2O,
    cargo_type="RNP + ssDNA HDR template", target_gene="EGFP construct (EGFP->BFP point-mutation HDR locus)",
    model_type=_EGFP_BFP_MODEL, delivery_target="in vitro cell culture",
    dose=7.7, dose_unit="nM RNP",
    value_name="gene knocked-out population (%), flow cytometry (EGFP-/BFP- population)",
    value=59.6,
    notes="Results 3.5, page 13, 1st paragraph. Paired with the 11.4% gene-correction value above.",
))
EXPERIMENTS.append(dict(
    formulation_id=LEAD_HDR_H2O,
    cargo_type="RNP + ssDNA HDR template", target_gene="EGFP construct (EGFP->BFP point-mutation HDR locus)",
    model_type=_EGFP_BFP_MODEL, delivery_target="in vitro cell culture",
    dose=15, dose_unit="nM RNP",
    value_name="gene corrected population (%), flow cytometry (BFP+ gain) -- dose-escalation endpoint",
    value=19.2,
    notes="Results 3.5, page 13, last paragraph. Reported alongside 95% cell viability (MTS assay, Fig. 5C) at this dose.",
))

# --- LNP-RNP-HDR dose-response EC50s (water vs HEPES, Fig. 5D) ---
EXPERIMENTS.append(dict(
    formulation_id=LEAD_HDR_H2O,
    cargo_type="RNP + ssDNA HDR template", target_gene="EGFP construct (EGFP->BFP point-mutation HDR locus)",
    model_type=_EGFP_BFP_MODEL, delivery_target="in vitro cell culture",
    value_name="EC50 for dose-dependent gene correction (%BFP+), agonist-vs-response fit",
    value=7, dose_unit="nM RNP (EC50)",
    notes="Fig. 5D / Results 3.5, page 13. r^2 = 0.96.",
))
EXPERIMENTS.append(dict(
    formulation_id=LEAD_HDR_HEPES,
    cargo_type="RNP + ssDNA HDR template", target_gene="EGFP construct (EGFP->BFP point-mutation HDR locus)",
    model_type=_EGFP_BFP_MODEL, delivery_target="in vitro cell culture",
    value_name="EC50 for dose-dependent gene correction (%BFP+), agonist-vs-response fit",
    value=47, dose_unit="nM RNP (EC50)",
    notes="Fig. 5D / Results 3.5, page 13. r^2 = 0.79.",
))
EXPERIMENTS.append(dict(
    formulation_id=LEAD_HDR_H2O,
    cargo_type="RNP + ssDNA HDR template", target_gene="EGFP construct (EGFP->BFP point-mutation HDR locus)",
    model_type=_EGFP_BFP_MODEL, delivery_target="in vitro cell culture",
    value_name="EC50 for dose-dependent gene knock-out (HDR-formulation), agonist-vs-response fit",
    value=1, dose_unit="nM RNP (EC50)",
    notes="Fig. 5D / Results 3.5, page 13. r^2 = 0.97.",
))
EXPERIMENTS.append(dict(
    formulation_id=LEAD_HDR_HEPES,
    cargo_type="RNP + ssDNA HDR template", target_gene="EGFP construct (EGFP->BFP point-mutation HDR locus)",
    model_type=_EGFP_BFP_MODEL, delivery_target="in vitro cell culture",
    value_name="EC50 for dose-dependent gene knock-out (HDR-formulation), agonist-vs-response fit",
    value=10, dose_unit="nM RNP (EC50)",
    notes="Fig. 5D / Results 3.5, page 13. r^2 = 0.86.",
))

# --- Figure 5B heatmap: relative gene-correction ratio (%) -- HDR
# incidence as % of the total gene-edited (knock-out + corrected)
# population. 30 printed values (5 ratios x 3 DOTAP% x 2 buffers). ---
_FIG5B_H2O = {
    "1to2": {0.25: 15.6, 2: 12.5, 5: 10.3},
    "1to3.8": {0.25: 15.3, 2: 14.1, 5: 12.9},
    "1to5": {0.25: 16.1, 2: 12.9, 5: 13.0},
    "1to10": {0.25: 15.9, 2: 14.1, 5: 14.8},
    "1to20": {0.25: 13.9, 2: 13.9, 5: 13.3},
}
_FIG5B_HEPES = {
    "1to2": {0.25: 7.6, 2: 4.0, 5: 7.8},
    "1to3.8": {0.25: 9.2, 2: 8.1, 5: 8.6},
    "1to5": {0.25: 13.6, 2: 8.5, 5: 9.3},
    "1to10": {0.25: 10.1, 2: 5.8, 5: 9.1},
    "1to20": {0.25: 7.8, 2: 5.0, 5: 11.6},
}
for _buf_code, _grid in [("H2O", _FIG5B_H2O), ("HEPES", _FIG5B_HEPES)]:
    for _ratio, _by_dotap in _grid.items():
        for _dotap, _val in _by_dotap.items():
            EXPERIMENTS.append(dict(
                formulation_id=f"Walther2022_RNPHDR_{_buf_code}_DOTAP{_dotap}_ratio{_ratio}",
                cargo_type="RNP + ssDNA HDR template",
                target_gene="EGFP construct (EGFP->BFP point-mutation HDR locus)",
                model_type=_EGFP_BFP_MODEL, delivery_target="in vitro cell culture",
                dose=7.7, dose_unit="nM RNP",
                value_name="relative gene correction ratio (%, HDR incidence within total gene-edited population)",
                value=_val,
                notes=(
                    f"Fig. 5B heatmap, printed cell value. RNP:HDR-template = "
                    f"{_HDR_RATIO_LABELS[_ratio]}, {_dotap} mol% DOTAP, "
                    f"{'nuclease-free water' if _buf_code=='H2O' else '50 mM HEPES buffer'}."
                ),
            ))

# --- Qualitative findings (no single clean printed number) ---
EXPERIMENTS.append(dict(
    formulation_id=None,
    cargo_type="SpCas9 protein (production QC, not an LNP experiment)",
    target_gene=None, model_type="in vitro cleavage activity assay (linearized EGFP-locus plasmid)",
    delivery_target="protein QC", value_name="relative SpCas9 in vitro cleavage activity retained after ~1 year storage at -80C",
    value=None,
    notes=(
        "Results 3.1 / Fig. 1C / Fig. S3: activity after 12 months of storage "
        "did not differ significantly from the positive commercial SpCas9 "
        "control at the same timepoint; recombinant SpCas9 (in-house "
        "ClearColi-produced, His-tag purified) was stable for >=1 year. "
        "Qualitative only -- Fig. S3's line graph has no single printed "
        "numeric value at the 1-year (day ~366) timepoint."
    ),
))
EXPERIMENTS.append(dict(
    formulation_id=LEAD_HDR_H2O,
    cargo_type="RNP + ssDNA HDR template", target_gene="EGFP construct (EGFP->BFP point-mutation HDR locus)",
    model_type=_EGFP_BFP_MODEL, delivery_target="in vitro cell culture",
    value_name="cell viability (%) across the RNP dose-escalation range, MTS assay",
    value=None,
    notes=(
        "Fig. 5C: cell viability decreased slightly over the concentration "
        "range but stayed above ~90% throughout, for both the water and "
        "HEPES lead HDR formulations. Qualitative range only -- no single "
        "clean printed number across the whole curve (the 95% figure at the "
        "specific 15 nM dose-escalation endpoint is captured separately above)."
    ),
))

# ---------------------------------------------------------------------
# DATA: sgRNA sequences (Table S1). Sequences converted from the paper's
# RNA notation (U) to DNA notation (T) for consistency with the other
# loader scripts' sgrna_sequences rows. Both are 2'-O-methyl and
# phosphorothioate end-modified per Methods 2.1 (not representable in
# this schema -- noted here only).
# ---------------------------------------------------------------------
SGRNA_SEQUENCES = [
    dict(
        sgrna_id="Walther2022_sgStoplight", target_sequence="GGACAGTACTCCGCTCGAGT",
        target_gene="Stoplight construct (mCherry->EGFP frameshift reporter)",
        note="Table S1. 2'-O-methyl / phosphorothioate end-modified (Methods 2.1). See docstring for row-assignment caveat.",
    ),
    dict(
        sgrna_id="Walther2022_sgEGFP", target_sequence="GCTGAAGCACTGCACGCCGT",
        target_gene="EGFP construct (EGFP->BFP point-mutation HDR reporter)",
        note="Table S1. 2'-O-methyl / phosphorothioate end-modified (Methods 2.1). See docstring for row-assignment caveat.",
    ),
]

# ---------------------------------------------------------------------
# DATA: PCR primers (Table S2)
# ---------------------------------------------------------------------
PCR_PRIMERS = [
    dict(
        primer_name="Stoplight (T7E1)",
        forward_primer="GAAGGGCGAGATCAAGCAGA", reverse_primer="GGTCTTGTAGTTGCCGTCGT",
        purpose="T7E1 mismatch-cleavage assay amplicon, Stoplight (mCherry->EGFP) locus",
    ),
    dict(
        primer_name="Stoplight (TIDE)",
        forward_primer="GGACGGCGAGTTCATCTACA", reverse_primer="CTTCATGTGGTCGGGGTAGC",
        purpose="TIDE (Sanger sequencing) amplicon, Stoplight (mCherry->EGFP) locus",
    ),
    dict(
        primer_name="EGFP (T7E1)",
        forward_primer="CGTAAACGGCCACAAGTTCA", reverse_primer="GTCCATGCCGAGAGTGATCC",
        purpose="T7E1 mismatch-cleavage assay amplicon, EGFP->BFP locus",
    ),
]


# ---------------------------------------------------------------------
# main()
# ---------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--db", required=True, help="Path to lnp.db, e.g. /home/em3g20/lnp/lnp.db")
    args = ap.parse_args()

    con = sqlite3.connect(args.db)
    con.execute("PRAGMA foreign_keys = ON;")
    cur = con.cursor()

    print(f"Applying schema (CREATE TABLE IF NOT EXISTS) to {args.db} ...")
    cur.executescript(SCHEMA_SQL)

    # --- idempotency: wipe any rows previously loaded from this dataset ---
    print("Clearing any previous rows from this dataset (safe re-run) ...")
    cur.execute("DELETE FROM pcr_primers WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM sgrna_sequences WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM experiments WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM physicochemical_measurements WHERE source_dataset = ?", (DATASET_ID,))
    cur.execute("DELETE FROM formulations WHERE source_dataset = ?", (DATASET_ID,))
    # NOTE: lipids and source_datasets are deliberately NOT deleted here --
    # same cross-dataset-sharing reason documented in the Im2024/Lu2025
    # scripts. DOPE, cholesterol and DOTAP here are very likely to already
    # be owned by the lu2025_spleen_tropic_lnp (and/or im2024_crispr_
    # cas9_lnp) dataset in your live db; the ownership-aware upsert below
    # reuses those rows read-only rather than fighting over them.

    # --- publications (keep existing row if this DOI is already present) ---
    cur.execute("SELECT publication_id FROM publications WHERE doi = ?", (PUB_DOI,))
    row = cur.fetchone()
    if row:
        publication_id = row[0]
    else:
        cur.execute(
            "INSERT INTO publications (doi, pmid, title, journal, year, authors, url) "
            "VALUES (:doi, :pmid, :title, :journal, :year, :authors, :url)",
            PUBLICATION,
        )
        publication_id = cur.lastrowid
    print(f"publication_id = {publication_id}")

    # --- source_datasets (upsert -- n_records filled in after we know the counts) ---
    n_records = len(LIPIDS) + len(FORMULATIONS) + len(PHYS_MEASUREMENTS) + \
        len(EXPERIMENTS) + len(SGRNA_SEQUENCES) + len(PCR_PRIMERS)
    SOURCE_DATASET["n_records"] = n_records
    if cur.execute("SELECT 1 FROM source_datasets WHERE dataset_id = ?", (DATASET_ID,)).fetchone():
        cur.execute(
            "UPDATE source_datasets SET dataset_name=:dataset_name, source_url=:source_url, "
            "local_path=:local_path, file_format=:file_format, description=:description, "
            "n_records=:n_records WHERE dataset_id=:dataset_id",
            SOURCE_DATASET,
        )
    else:
        cur.execute(
            "INSERT INTO source_datasets (dataset_id, dataset_name, source_url, local_path, "
            "file_format, description, n_records) VALUES "
            "(:dataset_id, :dataset_name, :source_url, :local_path, :file_format, :description, :n_records)",
            SOURCE_DATASET,
        )

    # --- lipids (ownership-aware upsert -- see Im2024/Lu2025 scripts for the full rationale) ---
    lipid_ids = {}
    for l in LIPIDS:
        owned = cur.execute(
            "SELECT lipid_id FROM lipids WHERE source_dataset = ? AND lipid_code = ?",
            (DATASET_ID, l["lipid_code"]),
        ).fetchone()
        if owned:
            lipid_id = owned[0]
            cur.execute(
                "UPDATE lipids SET smiles = ?, canonical_smiles = ?, lipid_class = ?, "
                "common_name = ? WHERE lipid_id = ?",
                (l["smiles"], l["smiles"], l["lipid_class"], l["common_name"], lipid_id),
            )
        else:
            shared = cur.execute(
                "SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (l["smiles"],)
            ).fetchone()
            if shared:
                lipid_id = shared[0]  # reuse as-is, untouched
            else:
                cur.execute(
                    "INSERT INTO lipids (smiles, canonical_smiles, lipid_class, common_name, "
                    "lipid_code, source_dataset) VALUES (?, ?, ?, ?, ?, ?)",
                    (l["smiles"], l["smiles"], l["lipid_class"], l["common_name"], l["lipid_code"], DATASET_ID),
                )
                lipid_id = cur.lastrowid
        lipid_ids[l["lipid_code"]] = lipid_id
    print(f"lipids loaded: {len(lipid_ids)} -> {lipid_ids}")

    # --- formulations ---
    for f in FORMULATIONS:
        cur.execute(
            """INSERT INTO formulations
               (formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id, fifth_component_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct, fifth_component_mol_pct,
                mixing_method, aqueous_buffer, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (
                f["formulation_id"], DATASET_ID, publication_id,
                lipid_ids.get(f.get("ionizable")), lipid_ids.get(f.get("helper")),
                lipid_ids.get(f.get("peg")), lipid_ids.get(f.get("sterol")),
                lipid_ids.get(f.get("fifth_component")),
                f.get("ionizable_mol_pct"), f.get("helper_mol_pct"),
                f.get("sterol_mol_pct"), f.get("peg_mol_pct"), f.get("fifth_component_mol_pct"),
                f.get("mixing_method"), f.get("aqueous_buffer"), f.get("notes"),
            ),
        )
    print(f"formulations loaded: {len(FORMULATIONS)}")

    # --- physicochemical_measurements ---
    for m in PHYS_MEASUREMENTS:
        cur.execute(
            """INSERT INTO physicochemical_measurements
               (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                encapsulation_efficiency_pct, batch_or_replicate_label)
               VALUES (?, ?, ?, ?, ?, ?, ?)""",
            (m.get("formulation_id"), DATASET_ID, m.get("size_nm"), m.get("pdi"),
             m.get("zeta_potential_mv"), m.get("encapsulation_efficiency_pct"),
             m.get("batch_or_replicate_label")),
        )
    print(f"physicochemical_measurements loaded: {len(PHYS_MEASUREMENTS)}")

    # --- experiments ---
    for e in EXPERIMENTS:
        cur.execute(
            """INSERT INTO experiments
               (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                model_type, delivery_target, route_of_administration, dose, dose_unit,
                value_name, value, batch_or_individual_or_barcoded, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (
                e.get("formulation_id"), DATASET_ID, publication_id, e.get("cargo_type"),
                e.get("target_gene"), e.get("model_type"), e.get("delivery_target"),
                e.get("route_of_administration"), e.get("dose"), e.get("dose_unit"),
                e.get("value_name"), e.get("value"), e.get("batch_or_individual_or_barcoded"),
                e.get("notes"),
            ),
        )
    print(f"experiments loaded: {len(EXPERIMENTS)}")

    # --- sgrna_sequences ---
    for s in SGRNA_SEQUENCES:
        cur.execute(
            "INSERT OR REPLACE INTO sgrna_sequences (sgrna_id, target_sequence, pam, target_gene, "
            "publication_id, source_dataset) VALUES (?, ?, ?, ?, ?, ?)",
            (s["sgrna_id"], s["target_sequence"], s.get("pam"), s["target_gene"], publication_id, DATASET_ID),
        )
    print(f"sgrna_sequences loaded: {len(SGRNA_SEQUENCES)}")

    # --- pcr_primers ---
    for p in PCR_PRIMERS:
        cur.execute(
            "INSERT INTO pcr_primers (primer_name, forward_primer, reverse_primer, purpose, "
            "publication_id, source_dataset) VALUES (?, ?, ?, ?, ?, ?)",
            (p["primer_name"], p["forward_primer"], p["reverse_primer"], p["purpose"],
             publication_id, DATASET_ID),
        )
    print(f"pcr_primers loaded: {len(PCR_PRIMERS)}")

    con.commit()

    # --- summary ---
    print("\nDone. Row counts tagged source_dataset = '%s':" % DATASET_ID)
    for tbl, col in [
        ("lipids", "source_dataset"), ("formulations", "source_dataset"),
        ("physicochemical_measurements", "source_dataset"), ("experiments", "source_dataset"),
        ("sgrna_sequences", "source_dataset"), ("pcr_primers", "source_dataset"),
    ]:
        n = cur.execute(f"SELECT COUNT(*) FROM {tbl} WHERE {col} = ?", (DATASET_ID,)).fetchone()[0]
        print(f"  {tbl:32s} {n}")
    con.close()


if __name__ == "__main__":
    sys.exit(main())