#!/usr/bin/env python3
"""
load_pardi2017_zika_mrna_lnp.py

Loader for Pardi, Hogan, Pelc et al. 2017 (Nature 543, 248-251), "Zika virus
protection by a single low-dose nucleoside-modified mRNA vaccination."
DOI 10.1038/nature21428. Weissman/Karikó/Acuitas mRNA-LNP vaccine paper: a
single low-dose intradermal immunization with nucleoside-modified (N1-methyl-
pseudouridine) ZIKV prM-E-encoding mRNA, LNP-encapsulated, protects mice and
rhesus macaques against ZIKV challenge.

SCOPE. This is a VACCINE immunogenicity + viral-challenge-protection paper,
not a gene-silencing dose-response paper like most of this database's other
loaders. All individual-animal source-data tables shipped with the paper are
loaded: Figure 1 (C57BL/6 + BALB/c mouse T-cell/IgG/NAb kinetics, MOESM380),
Figure 2 (BALB/c viral challenge, two independent cohorts, MOESM382),
Figure 3 (rhesus macaque IgG/NAb immunogenicity, MOESM384), Figure 4 (rhesus
macaque viral challenge, MOESM386), Extended Data Figure 2 (mouse CD4 T-cell
polyfunctionality, MOESM387), Extended Data Figure 3 (mouse IgG concentration
in ug/ml, a distinct readout from Fig. 1's endpoint-dilution titer, MOESM388),
and Extended Data Figure 4 (macaque MR-766 PRNT/RVP NAb, MOESM389). One
formulation row and one physicochemical_measurements row cover the whole
paper (single LNP composition used throughout, per Methods).

Every numeric value below is read programmatically at runtime from the
source .xlsx files with pandas (header=None; each file packs several stacked
sub-tables per single-sheet "Sheet1", blank-row separated, multi-row
headers) -- nothing is hand-transcribed. Row/column offsets were indepen-
dently re-verified against the live dataframes (not just copied from the
build brief) before this script was written, and every NaN/populated-cell
count used to decide which rows exist is computed with pandas' own
`.notna()` at runtime, never hand-counted -- two hand-counts in this
paper's own build brief turned out to be wrong when checked this way (see
DISCREPANCIES FOUND below), which is exactly why this script never hardcodes
"row X has N non-null cells" and instead always asks pandas directly.

DELIBERATELY EXCLUDED: Extended Data Figure 5 source data (MOESM390),
a neutralization standard curve for Ab3594, a human anti-ZIKV monoclonal
antibody used only as a PRNT assay positive control (% plaque-forming-unit
reduction vs four Ab3594 concentrations, n=4 points, Vero cells). This is
reagent/assay QC, not a measurement on an LNP formulation or a vaccinated
animal -- it doesn't fit this schema (no formulation, no animal, no dose)
and isn't "data about an LNP" in the sense this database otherwise means,
so it is left out entirely, consistent with how this database's other
loaders exclude pure assay-validation data.

LIPID IDENTITY / FORMULATION. Methods (verbatim): "LNPs used in this study
were similar in composition to those described previously [Maier et al. 2013
Mol Ther; Jayaraman et al. 2012 Angew Chem Int Ed], which contain an
ionizable cationic lipid (proprietary to Acuitas), phosphatidylcholine,
cholesterol and PEG-lipid (with a ratio of 50:10:38.5:1.5 mol/mol) and were
encapsulated at an RNA to total lipid ratio of around 0.05 (wt/wt). The LNPs
had a diameter of around 80 nm as measured by dynamic light scattering."
Three of the four components are NEVER given a disclosed chemical structure
anywhere in this paper: "an ionizable cationic lipid (proprietary to
Acuitas)" (no name, no structure), generic "phosphatidylcholine" (no acyl
chain length -- NOT assumed to be DSPC even though DSPC is what this
database's own Jayaraman 2012 loader uses at the identical 50:10:38.5:1.5
ratio), and generic "PEG-lipid" (no PEG MW, no anchor lipid). These three
are loaded as honest name-only stub `lipids` rows: canonical_smiles=None,
smiles="" (the same convention load_jayaraman2012_dlinmc3dma.py already uses
for its own PEG-lipid stub). The identical 50:10:38.5:1.5 molar ratio and
the direct Methods citation to Jayaraman et al. 2012 (this database's own
`Jayaraman2012_MC3-56lipid-SAR` dataset, the paper that discovered
DLin-MC3-DMA at that exact ratio) are circumstantial evidence that the
undisclosed ionizable lipid could be MC3 or a close proprietary Acuitas
relative -- that circumstantial context is recorded in the lipid's
common_name and in the formulation notes for a future reader, but it is
NOT acted on structurally: no SMILES is guessed or assigned for it. Only
cholesterol gets a real, RDKit-verified SMILES (CHOLESTEROL_SMILES, reused
verbatim from load_jayaraman2012_dlinmc3dma.py / load_li2024_119-23_4crlipid.py
so cross-dataset dedup via the `lipids.canonical_smiles` UNIQUE constraint
works correctly).

CENSORED ("<X") VALUES. Two tables print "<X" placeholder text for viral
loads below the qRT-PCR limit of detection: Figure 2 uses "<200" (200 RNA
copies/ml, the mouse LOD per Methods: "Assay sensitivity was ... 200 copies
per ml for mouse samples"), Figure 4 uses "<50" (50 copies/ml, the macaque
LOD: "50 copies per ml for macaque"). Per this database's existing pattern
for a printed threshold qualifier (mirrors how load_jayaraman2012_dlinmc3dma.py
stores a printed ">0.03 mg/kg" ED50 as value=0.03 with a threshold note, same
idea, opposite-direction inequality), the numeric threshold itself (200 or
50) is stored as `value`, and `notes` states explicitly that this is a
below-limit-of-detection ceiling, not a real measured titre. No row is
skipped/NULLed and no sub-threshold number is invented. Separately, and NOT
requiring any special handling in this script: the paper's NAb EC50 titres
(PRNT/FRNT/RVP, Figs 1c/1d/1f/1g/3b/3c/Ext. Data Fig. 4a/4b) already have
their own below-LOD values pre-substituted by the paper's own authors before
the source-data files were produced -- Methods states "values below the
limit of detection are reported as half of the limit of detection" for
these assays (hence the flat "20"/"100"/"15"/"5" etc. values appearing for
some poly(C)-control columns) -- these are ordinary printed numbers in the
spreadsheet, loaded as-is like any other value; no "<"/censoring bookkeeping
applies to them.

FOUR DISTINCT ZIKV STRAINS. The paper uses four different ZIKV
strains/isolates for different purposes -- conflating them would be wrong,
so the strain is always named in `value_name` and/or `notes`:
  - MR-766 (African lineage, Uganda 1947): PRNT neutralization assay
    (Fig. 1c mice, Fig. 3b uses a DIFFERENT strain -- see below -- and
    Ext. Data Fig. 4a macaques) and as the RVP pseudovirus backbone for the
    macaque MR-766 RVP assay (Ext. Data Fig. 4b).
  - H/PF/2013 (Asian lineage, French Polynesia 2013): the vaccine's own
    encoded prM-E antigen sequence, AND the RVP neutralization assay strain
    for Fig. 1d (mice) and Fig. 3c (macaques).
  - MEX I-44 (Asian lineage, Mexico 2016): FRNT neutralization assay,
    Fig. 3b macaques only -- a different assay format (focus-reduction, not
    plaque-reduction) and a different strain from Fig. 1c/Ext. Data Fig. 4a's
    MR-766 PRNT, even though both are loosely "neutralizing antibody titer".
  - PRVABC59: the live CHALLENGE virus for both mouse studies (Fig. 2a/2b,
    200 PFU IV) and the macaque study (Fig. 4, 10^4 TCID50 subcutaneous).
Fig. 3b (MEX I-44 FRNT) and Fig. 3c (H/PF/2013 RVP) are kept as separate
`value_name` series from Ext. Data Fig. 4a (MR-766 PRNT) and Ext. Data
Fig. 4b (MR-766 RVP) respectively -- same animals, same weeks in some cases,
genuinely different assay+strain combinations, not redundant re-plots.

COHORT-ID-PREFIXING SCHEME (mice only; macaque IDs are real, globally-unique
animal tags and are used bare). Mouse animal IDs like "Z3" or "C1" are only
unique WITHIN one figure/cohort's own table, not globally across the paper:
  - "C57BL6-" prefix: the single 12-mouse cohort (4x poly(C) "C1"-"C4" +
    8x ZIKV "Z1"-"Z8") that Fig. 1a/1b/1c/1d, Ext. Data Fig. 2, and Ext.
    Data Fig. 3a all draw on. Verified identical across all five tables
    (same header row layout, same C1-C4/Z1-Z8 ID sets) before assuming
    animal-identity continuity.
  - "BALB1-" prefix: a second, different 15-mouse cohort (5x poly(C)
    "C1"-"C5" + 10x ZIKV "Z1"-"Z10") that Fig. 1e/1f/1g, Ext. Data Fig. 3b,
    and the Figure 2 "20-week/long-term challenge" sub-table (5+10 animals,
    same ID layout) all draw on -- reused across all five so a user could,
    in principle, group rows by animal.
  - "BALB2-" prefix: a wholly separate, non-overlapping 18-mouse cohort
    (9x poly(C) "C1"-"C9" + 9x ZIKV "Z1"-"Z9") used ONLY in the Figure 2
    "2-week/short-term challenge" sub-table. Despite reusing the same
    "C1".."Z9"-style short labels, this is NOT the same physical mice as
    BALB1 (different n, different table, different challenge timepoint) --
    prefixed separately so replicate_label stays globally unambiguous.
  - Macaque IDs (6858, 150796, 150250, ... ) are real, globally-unique
    animal tags reused correctly by the paper itself across Fig. 3, Fig. 4,
    Ext. Data Fig. 4, and Extended Data Table 1 -- used bare (no prefix).
    The three dose-cohort groupings (600/200/50 ug) were cross-checked
    against a direct read of Extended Data Table 1 (PDF p.12, a scanned
    table not in any of the 7 xlsx files) and match exactly: Group 1 (600
    ug) = 6858, 150250, 150793, 150796*; Group 2 (200 ug) = 150251, 150795,
    150798*; Group 3 (50 ug) = 6857*, 150252*, 150794* ("*" = challenged in
    Fig. 4 -- exactly the 5 vaccinated animals Fig. 4 uses); Group 4
    (unimmunized challenge-control) = 6143*, 6154*, 6076*, 6150*, 6211*,
    6157* -- all six "*", exactly the 6 controls Fig. 4 uses. 1+1+3+6 = 11
    challenged animals total, matching Fig. 4's row count exactly.

FIELD-MAPPING NOTES (this schema's generic experiments columns, applied to
a vaccine paper rather than a gene-silencing paper):
  - `target_gene` = NULL for every row in this loader. There is no gene
    knockdown here; this column is reserved elsewhere in this database for
    a literal knocked-down gene symbol, which doesn't apply to a vaccine
    antigen or an antibody titer.
  - `dose` / `dose_unit` = the LNP mRNA VACCINE dose only (30 ug fixed per
    mouse regardless of strain; 600/200/50 ug per macaque by cohort — see
    above). Challenge-virus amounts/routes (200 PFU IV for mice, 10^4
    TCID50 subcutaneous for macaques) are NOT put in dose/dose_unit (that
    field is reserved for "the LNP dose" consistently across every row in
    this loader) -- they go in `notes` instead.
  - No dedicated timepoint column exists anywhere in this schema. Week/day
    is baked directly into `value_name` text, e.g. "E-specific IgG endpoint
    dilution titer, C57BL/6 mice, week 4 post-vaccination (Fig. 1b)" --
    the same convention this database's other loaders already use.
  - `replicate_label` = the individual animal ID exactly as printed, cohort-
    prefixed for mice per the scheme above, bare for macaques.
  - `notes` carries: the figure/panel citation, the specific viral strain
    where more than one exists for that readout, challenge-virus dose/route
    where relevant, and the below-LOD flag/threshold explanation for
    censored viral-load cells.

Fig. 4 has 6 never-vaccinated challenge-control macaques in addition to the
5 vaccinated macaques being re-challenged. The 6 controls get
cargo_type="none (unvaccinated challenge control)", dose=None, dose_unit=None,
formulation_id=None (they never received any LNP at all) -- the same
NULL-formulation_id convention this database already uses elsewhere for a
row with no real formulation to point to (e.g. load_xue2024_cad_lipids.py's
pooled-mixture row).

DISCREPANCIES FOUND vs. the build brief (independently re-verified against
the live dataframes/PDF, per the brief's own request to check hand-counts
rather than trust them blindly):
  1. Figure 1g (MOESM380), week-12 row (row 85): the brief's hand-count
     claimed "ZIKV Z9 (col14) is NaN". Reading the live cell values shows
     Z9 (col 14) = 12268.43 (populated); it is actually Z10 (col 15) that
     is NaN. The brief's total row count for this sub-table (9 populated
     ZIKV animals that week) was still numerically correct -- only the
     specific animal identity was wrong. This script never hardcodes which
     column is NaN; it asks pandas `.notna()` directly, so this is a
     non-issue for the loaded data, just a correction worth recording.
  2. Figure 3a (MOESM384), week-12 row (row 11): the brief's hand-count
     claimed "only 150250 and 150793 populated (both=102400)". The live
     data show a THIRD populated value that the brief's hand-count missed:
     150795 is also 102400 that week. Same for Figure 3b's parallel week-12
     row, which the brief asserted (without independently re-deriving it)
     has "the SAME NaN pattern/shape as Fig. 3a" -- again, this script
     computes each table's populated-cell set independently and
     programmatically rather than assuming Fig. 3a and 3b's NaN patterns
     match, so any such difference is picked up correctly regardless.
  3. Figure 2's panel-letter labels: the MOESM382 source-data file's own
     internal sub-table headings read "Figure 2a: ... at 20 weeks
     post-vaccination" (the 5 poly(C) + 10 ZIKV cohort) and "Figure 2b:
     ... at 2 weeks post-vaccination" (the 9+9 cohort). But the PUBLISHED
     main-text Figure 2 legend states the opposite pairing: "challenged by
     intravenous injection of 200 PFU ZIKV PRVABC59 at 2 weeks (a; n=9 per
     group) or 20 weeks (b; n=5 control mice; n=10 ZIKV mRNA-LNP mice)" --
     i.e. per the legend, panel (a) is the 2-week/9+9 cohort and panel (b)
     is the 20-week/5+10 cohort, the reverse of how the Excel file's own
     sub-table titles are numbered. This script sidesteps the ambiguity by
     citing these two sub-tables primarily by TIMEPOINT/COHORT ("20-week/
     long-term challenge, BALB1 cohort" and "2-week/short-term challenge,
     BALB2 cohort") in `value_name`/`notes` rather than committing to a
     panel letter, and records this apparent label swap here rather than
     guessing which side is "right". The underlying values themselves are
     unaffected either way -- this is purely a citation-label question.
  4. Two places in the source data print a literal boundary value ("50" in
     Fig. 4's day-1 row for macaque 6143, "200" in Fig. 2b's day-3 row for
     mouse C7) rather than the "<50"/"<200" censored-placeholder text used
     everywhere else at that same limit of detection. These are loaded as
     ordinary real measured values (not treated as censored), exactly as
     printed -- a value sitting exactly at the LOD is still a directly
     reported number, not a "<" qualifier.

SANITY CHECKS (performed against this script's own runtime-parsed values,
cross-checked against the main text's own prose statements about its
figures -- see the loader's own printed spot-check summary and this
project's verification notes for exact numbers):
  - Main text: H/PF/2013 RVP NAb titre in C57BL/6 mice "reached
    approximately 10^5 at weeks 8-12" -- Fig. 1d week-8/12 ZIKV values are
    ~4.5x10^4 to ~5x10^5, consistent.
  - Main text: "In the short-term protection study, 8 out of 9 control mice
    showed the presence of viral RNA in the blood (viraemia) by day 3, with
    a median peak of around 14,000 copies per ml" -- this is the Figure 2
    "2-week/short-term" (BALB2, 9+9) sub-table's day-3 poly(C) column;
    median of all 9 printed values (276400, 2600, 42800, 63000, 9800,
    22000, 200, 14400, 3600) = 14400, matching "around 14,000" almost
    exactly. (Note: the brief's own paraphrase of this sentence, "median
    peak of 1,200 copies per ml", does not match either this table or the
    actual printed sentence -- the real quoted figure is "around 14,000";
    1,200 does not appear as a median anywhere in Figure 2's text. 1,200
    IS one of the five individual Fig. 2a/"20-week" poly(C) day-3 values,
    which may be the source of the brief's confusion.)
  - Main text: macaque MR-766 PRNT50 "peaked at about 400 at week 2" --
    Ext. Data Fig. 4a week-2 row, mean of the 10 macaques = ~384.
  - Main text: macaque H/PF/2013 RVP nAb "around 10,000 at week 2 and
    around 17,000 at week 4" -- Fig. 3c week-2/week-4 rows, means ~10,510
    and ~19,270 respectively (same order of magnitude, "around").
  - Main text: C57BL/6 MR-766 PRNT50 "peaked at around 1,300 at week 8" --
    Fig. 1c week-8 ZIKV mean = ~1,269.
  - Main text: BALB/c MR-766 PRNT50 "increased to a maximum of about 1,100
    at week 16" -- Fig. 1f week-16 ZIKV mean = ~1,125.
  - Main text: BALB/c H/PF/2013 RVP "rose to 50,000 at week 8 and remained
    above 20,000 until week 20" -- Fig. 1g week-8 ZIKV mean ~44,600 (same
    order), week-20 mean (8 populated animals) ~25,500 (>20,000).
"""

import argparse
import os
import sys
import warnings

import pandas as pd

warnings.filterwarnings("ignore", category=UserWarning)

DATASET_ID = "Pardi2017_ZikaVaccine_mRNA-LNP"
DOI = "10.1038/nature21428"
FORMULATION_ID = "Pardi2017_ZIKV-mRNA-LNP"

# Source-data .xlsx files are expected in a sibling "pardi2017_data/" directory next
# to this script (NOT hardcoded to any one machine's path) -- see --data-dir below to
# override. Original filenames were Nature's MOESMxxx_ESM.xlsx supplementary numbers;
# renamed here to their figure for readability. Get them from the paper's own
# supplementary-information download (Nature, DOI 10.1038/nature21428) if this
# directory is missing:
#   MOESM380_ESM.xlsx -> MOESM380_Fig1.xlsx   (Figure 1 source data)
#   MOESM382_ESM.xlsx -> MOESM382_Fig2.xlsx   (Figure 2 source data)
#   MOESM384_ESM.xlsx -> MOESM384_Fig3.xlsx   (Figure 3 source data)
#   MOESM386_ESM.xlsx -> MOESM386_Fig4.xlsx   (Figure 4 source data)
#   MOESM387_ESM.xlsx -> MOESM387_EDFig2.xlsx (Extended Data Figure 2 source data)
#   MOESM388_ESM.xlsx -> MOESM388_EDFig3.xlsx (Extended Data Figure 3 source data)
#   MOESM389_ESM.xlsx -> MOESM389_EDFig4.xlsx (Extended Data Figure 4 source data)
# MOESM390_ESM.xlsx (Extended Data Fig. 5, Ab3594 mAb standard curve) is deliberately
# NOT used -- see docstring DELIBERATELY EXCLUDED.
DEFAULT_DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "pardi2017_data")

CHOLESTEROL_SMILES = "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"

CARGO_ZIKV = "ZIKV prM-E mRNA (nucleoside-modified, N1-methylpseudouridine)"
CARGO_POLYC = "poly(C) RNA (irrelevant-sequence control)"
CARGO_NONE = "none (unvaccinated challenge control)"

MOUSE_DOSE = 30.0
MOUSE_DOSE_UNIT = "ug mRNA (total per animal, not weight-normalized)"
MOUSE_ROUTE = "intradermal, 4 sites x 30ul each, lower back, 3/10cc 29.5G insulin syringe"
MACAQUE_ROUTE = "intradermal, 10 sites x 60ul each, ketamine anaesthesia"

MACAQUE_DOSE_BY_ID = {
    "6858": 600.0, "150796": 600.0, "150250": 600.0, "150793": 600.0,
    "150795": 200.0, "150798": 200.0, "150251": 200.0,
    "150794": 50.0, "150252": 50.0, "6857": 50.0,
}
MACAQUE_DOSE_UNIT = "ug mRNA (total per animal, not weight-normalized)"
FIG4_CONTROL_IDS = ["6076", "6143", "6150", "6154", "6157", "6211"]

LOD_MOUSE = 200.0
LOD_MACAQUE = 50.0


def censored_to_value(cell, lod):
    """Parse a Fig.2/Fig.4-style cell: '<N' placeholder -> (lod, True); real number -> (float, False)."""
    if isinstance(cell, str) and cell.strip().startswith("<"):
        return lod, True
    return float(cell), False


# =====================================================================
# Schema (identical to prior loaders in this database)
# =====================================================================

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
    lipid_class              TEXT,
    common_name               TEXT,
    lipid_code                 TEXT,
    head_group_smiles            TEXT,
    linker_smiles                  TEXT,
    tail1_smiles                     TEXT,
    tail2_smiles                       TEXT,
    tail3_smiles                         TEXT,
    tail4_smiles                           TEXT,
    molecular_weight                         REAL,
    logp                                       REAL,
    tpsa                                         REAL,
    source_dataset                                 TEXT REFERENCES source_datasets(dataset_id),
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
"""


# =====================================================================
# Helpers (same conventions as prior loaders in this database)
# =====================================================================

def get_or_create_source_dataset(conn, dataset_id, name, local_path, file_format, description, dry_run):
    row = conn.execute("SELECT dataset_id FROM source_datasets WHERE dataset_id=?", (dataset_id,)).fetchone()
    if row:
        return
    if dry_run:
        print(f"  [DRY RUN] would insert source_datasets row '{dataset_id}'")
        return
    conn.execute(
        "INSERT INTO source_datasets (dataset_id, dataset_name, local_path, file_format, description) "
        "VALUES (?, ?, ?, ?, ?)",
        (dataset_id, name, local_path, file_format, description),
    )


def get_or_create_publication(conn, doi, title, journal, year, authors, url, dry_run):
    row = conn.execute("SELECT publication_id FROM publications WHERE doi=?", (doi,)).fetchone()
    if row:
        return row[0]
    if dry_run:
        print(f"  [DRY RUN] would insert publications row doi={doi}")
        return None
    cur = conn.execute(
        "INSERT INTO publications (doi, title, journal, year, authors, url) VALUES (?, ?, ?, ?, ?, ?)",
        (doi, title, journal, year, authors, url),
    )
    return cur.lastrowid


def get_or_create_lipid(conn, canonical_smiles, smiles, common_name, lipid_class, lipid_code,
                         molecular_weight, inchi_key, source_dataset, dry_run):
    if canonical_smiles:
        row = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles=?", (canonical_smiles,)).fetchone()
        if row:
            return row[0]
    else:
        row = conn.execute(
            "SELECT lipid_id FROM lipids WHERE common_name=? AND source_dataset=? AND canonical_smiles IS NULL",
            (common_name, source_dataset),
        ).fetchone()
        if row:
            return row[0]
    if dry_run:
        print(f"  [DRY RUN] would insert lipids row '{common_name}'")
        return None
    cur = conn.execute(
        "INSERT INTO lipids (smiles, canonical_smiles, inchi_key, lipid_class, common_name, lipid_code, "
        "molecular_weight, source_dataset) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
        (smiles or "", canonical_smiles, inchi_key, lipid_class, common_name, lipid_code,
         molecular_weight, source_dataset),
    )
    return cur.lastrowid


def get_or_create_formulation(conn, formulation_id, source_dataset, publication_id,
                               ionizable_id, helper_id, peg_id, sterol_id, fifth_id,
                               ionizable_pct, helper_pct, sterol_pct, peg_pct, fifth_pct,
                               mixing_method, aqueous_buffer, dialysis_buffer, notes, dry_run):
    row = conn.execute("SELECT formulation_id FROM formulations WHERE formulation_id=?", (formulation_id,)).fetchone()
    if row:
        return formulation_id
    if dry_run:
        print(f"  [DRY RUN] would insert formulations row '{formulation_id}'")
        return formulation_id
    conn.execute(
        "INSERT INTO formulations (formulation_id, source_dataset, publication_id, ionizable_lipid_id, "
        "helper_lipid_id, peg_lipid_id, sterol_lipid_id, fifth_component_lipid_id, ionizable_mol_pct, "
        "helper_mol_pct, sterol_mol_pct, peg_mol_pct, fifth_component_mol_pct, mixing_method, "
        "aqueous_buffer, dialysis_buffer, notes) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        (formulation_id, source_dataset, publication_id, ionizable_id, helper_id, peg_id, sterol_id, fifth_id,
         ionizable_pct, helper_pct, sterol_pct, peg_pct, fifth_pct, mixing_method, aqueous_buffer,
         dialysis_buffer, notes),
    )
    return formulation_id


def phys_exists(conn, formulation_id, batch_or_replicate_label):
    row = conn.execute(
        "SELECT measurement_id FROM physicochemical_measurements "
        "WHERE (formulation_id=? OR (formulation_id IS NULL AND ? IS NULL)) AND "
        "(batch_or_replicate_label=? OR (batch_or_replicate_label IS NULL AND ? IS NULL))",
        (formulation_id, formulation_id, batch_or_replicate_label, batch_or_replicate_label),
    ).fetchone()
    return row is not None


def insert_phys(conn, dry_run, formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                 encapsulation_efficiency_pct, batch_or_replicate_label):
    if phys_exists(conn, formulation_id, batch_or_replicate_label):
        return False
    if dry_run:
        print(f"  [DRY RUN] would insert physicochemical_measurements row for {formulation_id} "
              f"({batch_or_replicate_label})")
        return True
    conn.execute(
        "INSERT INTO physicochemical_measurements (formulation_id, source_dataset, size_nm, pdi, "
        "zeta_potential_mv, encapsulation_efficiency_pct, batch_or_replicate_label) "
        "VALUES (?, ?, ?, ?, ?, ?, ?)",
        (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
         encapsulation_efficiency_pct, batch_or_replicate_label),
    )
    return True


def experiment_exists(conn, formulation_id, value_name, dose, target_gene, replicate_label):
    row = conn.execute(
        "SELECT experiment_id FROM experiments WHERE "
        "(formulation_id=? OR (formulation_id IS NULL AND ? IS NULL)) AND value_name=? AND "
        "(dose=? OR (dose IS NULL AND ? IS NULL)) AND "
        "(target_gene=? OR (target_gene IS NULL AND ? IS NULL)) AND "
        "(replicate_label=? OR (replicate_label IS NULL AND ? IS NULL))",
        (formulation_id, formulation_id, value_name, dose, dose, target_gene, target_gene,
         replicate_label, replicate_label),
    ).fetchone()
    return row is not None


def insert_experiment(conn, dry_run, **kw):
    if experiment_exists(conn, kw.get("formulation_id"), kw["value_name"], kw.get("dose"),
                          kw.get("target_gene"), kw.get("replicate_label")):
        return False
    if dry_run:
        print(f"  [DRY RUN] would insert experiment: {kw['value_name']} "
              f"(formulation={kw.get('formulation_id')}, replicate={kw.get('replicate_label')})")
        return True
    cols = ["formulation_id", "source_dataset", "publication_id", "cargo_type", "target_gene", "model_type",
            "delivery_target", "route_of_administration", "dose", "dose_unit", "value_name", "value",
            "replicate_label", "notes"]
    vals = [kw.get(c) for c in cols]
    placeholders = ", ".join(["?"] * len(cols))
    conn.execute(f"INSERT INTO experiments ({', '.join(cols)}) VALUES ({placeholders})", vals)
    return True


# =====================================================================
# Excel extraction helpers
# =====================================================================

def read_sheet(path):
    return pd.read_excel(path, sheet_name="Sheet1", header=None)


def extract_series(df, id_row, id_cols, data_rows, timepoints):
    """Generic extractor for the paper's recurring layout: one header row of animal
    IDs at `id_row` (columns `id_cols`), followed by one data row per timepoint in
    `data_rows`/`timepoints` (same length, same column layout). Returns a list of
    (timepoint, animal_id_str, value_float) tuples for every populated cell --
    populated/NaN is always determined here via pandas .notna(), never hardcoded."""
    ids = [df.iat[id_row, c] for c in id_cols]
    out = []
    for r, tp in zip(data_rows, timepoints):
        for c, aid in zip(id_cols, ids):
            cell = df.iat[r, c]
            if pd.notna(cell):
                out.append((tp, str(int(aid)) if isinstance(aid, float) else str(aid), float(cell)))
    return out


# =====================================================================
# Main
# =====================================================================

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    ap.add_argument("--data-dir", default=DEFAULT_DATA_DIR,
                     help="Directory containing the 7 renamed source-data .xlsx files "
                          "(default: a 'pardi2017_data' folder next to this script). "
                          "See the comment above DEFAULT_DATA_DIR for the expected filenames.")
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--dry-run", action="store_true")
    group.add_argument("--commit", action="store_true")
    args = ap.parse_args()
    dry_run = args.dry_run

    F_FIG1 = os.path.join(args.data_dir, "MOESM380_Fig1.xlsx")
    F_FIG2 = os.path.join(args.data_dir, "MOESM382_Fig2.xlsx")
    F_FIG3 = os.path.join(args.data_dir, "MOESM384_Fig3.xlsx")
    F_FIG4 = os.path.join(args.data_dir, "MOESM386_Fig4.xlsx")
    F_EDF2 = os.path.join(args.data_dir, "MOESM387_EDFig2.xlsx")
    F_EDF3 = os.path.join(args.data_dir, "MOESM388_EDFig3.xlsx")
    F_EDF4 = os.path.join(args.data_dir, "MOESM389_EDFig4.xlsx")
    missing = [f for f in (F_FIG1, F_FIG2, F_FIG3, F_FIG4, F_EDF2, F_EDF3, F_EDF4) if not os.path.isfile(f)]
    if missing:
        print("ERROR: could not find the following required source-data file(s):")
        for f in missing:
            print(f"  {f}")
        print(f"\nExpected them under --data-dir (currently: {args.data_dir}). "
              "See the comment above DEFAULT_DATA_DIR near the top of this script for "
              "the expected filenames and where they come from.")
        sys.exit(1)

    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors
    except ImportError:
        print("ERROR: RDKit is required to canonicalize/validate SMILES for this loader.")
        sys.exit(1)

    import sqlite3
    conn = sqlite3.connect(args.db)
    conn.executescript(SCHEMA_SQL)

    print(f"=== {'DRY RUN' if dry_run else 'COMMIT'} mode ===\n")

    # ---------------------------------------------------------------
    # 1. source_datasets + publications
    # ---------------------------------------------------------------
    get_or_create_source_dataset(
        conn, DATASET_ID,
        "Pardi, Hogan, Pelc et al. 2017 -- nucleoside-modified ZIKV prM-E mRNA-LNP vaccine "
        "(mouse + rhesus macaque immunogenicity and viral-challenge protection)",
        "papers/pardi2017/nature21428.pdf + MOESM380/382/384/386/387/388/389 (MOESM390 excluded)",
        "pdf+xlsx",
        "Individual-animal source data for a ZIKV mRNA-LNP vaccine paper: mouse (C57BL/6, BALB/c) and "
        "rhesus macaque IgG titer/concentration, neutralizing-antibody EC50 (PRNT/FRNT/RVP against 3 "
        "distinct ZIKV strains), CD4 T-cell intracellular cytokine/polyfunctionality, and post-challenge "
        "plasma viral load (ZIKV RNA copies/ml, PRVABC59 challenge) data. One shared LNP formulation "
        "(ionizable lipid proprietary/undisclosed to Acuitas, phosphatidylcholine, cholesterol, PEG-lipid, "
        "50:10:38.5:1.5 mol%) across all figures. Ext. Data Fig. 5 (MOESM390, Ab3594 mAb neutralization "
        "standard curve -- reagent QC, not LNP/animal data) deliberately excluded. See module docstring "
        "for the full scope, censoring, cohort-ID-prefixing, four-ZIKV-strain, and lipid-identity caveats, "
        "plus a list of hand-count discrepancies found and corrected vs. this loader's build brief.",
        dry_run,
    )
    pub_id = get_or_create_publication(
        conn, DOI, "Zika virus protection by a single low-dose nucleoside-modified mRNA vaccination",
        "Nature", 2017,
        "Pardi N, Hogan MJ, Pelc RS, Muramatsu H, Andersen H, DeMaso CR, Dowd KA, Sutherland LL, Scearce RM, "
        "Parks R, Wagner W, Granados A, Greenhouse J, Walker M, Willis E, Yu JS, McGee CE, Sempowski GD, "
        "Mui BL, Tam YK, Huang YJ, Vanlandingham D, Holmes VM, Balachandran H, Sahu S, Lifton M, Higgs S, "
        "Hensley SE, Madden TD, Hope MJ, Karikó K, Santra S, Graham BS, Lewis MG, Pierson TC, Haynes BF, "
        "Weissman D",
        "https://doi.org/10.1038/nature21428",
        dry_run,
    )

    # ---------------------------------------------------------------
    # 2. Lipids: 3 name-only stubs + cholesterol
    # ---------------------------------------------------------------
    lid_ionizable = get_or_create_lipid(
        conn, None, "",
        "Acuitas proprietary ionizable cationic lipid (undisclosed structure). Circumstantial-only "
        "context (NOT used to assign a structure): used at the identical 50:10:38.5:1.5 mol% ratio as "
        "DLin-MC3-DMA in Jayaraman et al. 2012 (this database's Jayaraman2012_MC3-56lipid-SAR dataset), "
        "and this paper's own Methods cites that paper directly when describing the LNP composition -- "
        "suggestive that this could be MC3 or a close proprietary Acuitas relative, but never confirmed "
        "or named anywhere in the paper, so no SMILES is assigned.",
        "ionizable", None, None, None, DATASET_ID, dry_run,
    )
    lid_pc = get_or_create_lipid(
        conn, None, "",
        "phosphatidylcholine (unspecified acyl chains). Generic Methods term only -- no acyl chain "
        "length specified; NOT assumed to be DSPC despite DSPC being the phosphatidylcholine used at "
        "this identical molar ratio in Jayaraman et al. 2012.",
        "helper (phosphatidylcholine, unspecified)", None, None, None, DATASET_ID, dry_run,
    )
    lid_peg = get_or_create_lipid(
        conn, None, "",
        "PEG-lipid (unspecified, molecular weight/anchor not stated). Generic Methods term only -- no "
        "PEG molecular weight or lipid anchor specified anywhere in the paper.",
        "peg", None, None, None, DATASET_ID, dry_run,
    )
    mol_chol = Chem.MolFromSmiles(CHOLESTEROL_SMILES)
    lid_chol = get_or_create_lipid(
        conn, Chem.MolToSmiles(mol_chol), CHOLESTEROL_SMILES, "Cholesterol", "sterol", "Cholesterol",
        round(Descriptors.MolWt(mol_chol), 2), Chem.MolToInchiKey(mol_chol), DATASET_ID, dry_run,
    )

    if not dry_run and any(v is None for v in (lid_ionizable, lid_pc, lid_peg, lid_chol)):
        print("ERROR: failed to resolve one or more lipid rows.")
        conn.close()
        return

    # ---------------------------------------------------------------
    # 3. Formulation (one for the whole paper) + physicochemical row
    # ---------------------------------------------------------------
    get_or_create_formulation(
        conn, FORMULATION_ID, DATASET_ID, pub_id,
        lid_ionizable, lid_pc, lid_peg, lid_chol, None,
        50.0, 10.0, 38.5, 1.5, None,
        "self-assembly, aqueous mRNA (or poly(C) RNA) at pH 4.0 rapidly mixed with ethanol-dissolved "
        "lipids", None, None,
        "Methods (verbatim): 'LNPs used in this study were similar in composition to those described "
        "previously [Maier et al. 2013 Mol Ther; Jayaraman et al. 2012 Angew Chem Int Ed], which contain "
        "an ionizable cationic lipid (proprietary to Acuitas), phosphatidylcholine, cholesterol and "
        "PEG-lipid (with a ratio of 50:10:38.5:1.5 mol/mol) and were encapsulated at an RNA to total "
        "lipid ratio of around 0.05 (wt/wt). The LNPs had a diameter of around 80nm as measured by "
        "dynamic light scattering.' Same formulation used for both cargo types (ZIKV prM-E mRNA and "
        "poly(C) control RNA). Three of the four components (ionizable lipid, phosphatidylcholine, "
        "PEG-lipid) are never given a disclosed chemical structure in this paper -- see module docstring "
        "LIPID IDENTITY section for the circumstantial-but-unconfirmed MC3 hint and why it was not acted on.",
        dry_run,
    )
    insert_phys(
        conn, dry_run, FORMULATION_ID, DATASET_ID, 80.0, None, None, None,
        "Methods-stated value, no SD/n given, single value applies to both cargo types",
    )

    n_exp = 0

    # ---------------------------------------------------------------
    # 4. MOESM380 (Figure 1 source data) -- mouse T-cell/IgG/NAb kinetics
    # ---------------------------------------------------------------
    df1 = read_sheet(F_FIG1)

    # Fig 1a: CD4 T cell intracellular cytokines, C57BL/6, week 2 only (rows 6-17, cols 2-4)
    cyto_cols = {2: "IFN-gamma", 3: "TNF-alpha", 4: "IL-2"}
    for r in range(6, 18):
        group = df1.iat[r, 0]
        aid = df1.iat[r, 1]
        cargo = CARGO_POLYC if group == "poly(C)" else CARGO_ZIKV
        for c, cyto in cyto_cols.items():
            val = df1.iat[r, c]
            if pd.isna(val):
                continue
            n_exp += insert_experiment(
                conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
                cargo_type=cargo, model_type="C57BL/6 mouse",
                delivery_target="systemic (splenocyte intracellular cytokine staining)",
                route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
                value_name=f"CD4 T cell intracellular {cyto} positive, % of CD4 T cells, week 2 "
                           f"post-vaccination (Fig. 1a)",
                value=float(val), replicate_label=f"C57BL6-{aid}",
                notes="Fig. 1a. Splenocytes stimulated with ZIKV prM-E peptide pool, intracellular "
                      "cytokine staining, single timepoint (week 2).",
            )

    # Fig 1b: E-specific IgG endpoint dilution titer, C57BL/6 (header rows 23-24, data rows 25-28)
    for tp, aid, val in extract_series(df1, 24, list(range(1, 13)), [25, 26, 27, 28], [2, 4, 8, 12]):
        cargo = CARGO_POLYC if aid.startswith("C") else CARGO_ZIKV
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=cargo, model_type="C57BL/6 mouse", delivery_target="systemic (serum antibody)",
            route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
            value_name=f"ZIKV E-specific IgG endpoint dilution titer, C57BL/6 mice, week {tp} "
                       f"post-vaccination (Fig. 1b)",
            value=val, replicate_label=f"C57BL6-{aid}", notes="Fig. 1b; ELISA endpoint dilution titer.",
        )

    # Fig 1c: MR-766 PRNT NAb EC50, C57BL/6 (header rows 34-35, data rows 36-39)
    for tp, aid, val in extract_series(df1, 35, list(range(1, 13)), [36, 37, 38, 39], [2, 4, 8, 12]):
        cargo = CARGO_POLYC if aid.startswith("C") else CARGO_ZIKV
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=cargo, model_type="C57BL/6 mouse", delivery_target="systemic (serum antibody)",
            route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
            value_name=f"ZIKV MR-766 PRNT neutralizing antibody EC50, C57BL/6 mice, week {tp} "
                       f"post-vaccination (Fig. 1c)",
            value=val, replicate_label=f"C57BL6-{aid}",
            notes="Fig. 1c; plaque-reduction neutralization test against ZIKV MR-766 (African lineage). "
                  "Values below LOD are reported by the paper's authors as half of the assay LOD.",
        )

    # Fig 1d: H/PF/2013 RVP NAb EC50, C57BL/6 (header rows 46-47, data rows 48-49)
    for tp, aid, val in extract_series(df1, 47, list(range(1, 13)), [48, 49], [8, 12]):
        cargo = CARGO_POLYC if aid.startswith("C") else CARGO_ZIKV
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=cargo, model_type="C57BL/6 mouse", delivery_target="systemic (serum antibody)",
            route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
            value_name=f"ZIKV H/PF/2013 RVP neutralizing antibody EC50, C57BL/6 mice, week {tp} "
                       f"post-vaccination (Fig. 1d)",
            value=val, replicate_label=f"C57BL6-{aid}",
            notes="Fig. 1d; reporter virus particle (RVP) neutralization assay against ZIKV H/PF/2013 "
                  "(the vaccine's own encoded antigen strain, Asian lineage). Week-12 poly(C) values not "
                  "measured (absent from source table).",
        )

    # Fig 1e: E-specific IgG endpoint dilution titer, BALB/c (header rows 57-58, data rows 59-62)
    for tp, aid, val in extract_series(df1, 58, list(range(1, 16)), [59, 60, 61, 62], [2, 4, 8, 20]):
        cargo = CARGO_POLYC if aid.startswith("C") else CARGO_ZIKV
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=cargo, model_type="BALB/c mouse", delivery_target="systemic (serum antibody)",
            route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
            value_name=f"ZIKV E-specific IgG endpoint dilution titer, BALB/c mice, week {tp} "
                       f"post-vaccination (Fig. 1e)",
            value=val, replicate_label=f"BALB1-{aid}",
            notes="Fig. 1e; ELISA endpoint dilution titer. This cohort's titer assay covers weeks "
                  "2,4,8,20 only (skips weeks 12/16 even though other assays on this same cohort, e.g. "
                  "Ext. Data Fig. 3b, do include weeks 12/16 -- loaded exactly as tabulated).",
        )

    # Fig 1f: MR-766 PRNT NAb EC50, BALB/c (header rows 68-69, data rows 70-75)
    for tp, aid, val in extract_series(df1, 69, list(range(1, 16)), [70, 71, 72, 73, 74, 75],
                                        [2, 4, 8, 12, 16, 20]):
        cargo = CARGO_POLYC if aid.startswith("C") else CARGO_ZIKV
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=cargo, model_type="BALB/c mouse", delivery_target="systemic (serum antibody)",
            route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
            value_name=f"ZIKV MR-766 PRNT neutralizing antibody EC50, BALB/c mice, week {tp} "
                       f"post-vaccination (Fig. 1f)",
            value=val, replicate_label=f"BALB1-{aid}",
            notes="Fig. 1f; plaque-reduction neutralization test against ZIKV MR-766 (African lineage).",
        )

    # Fig 1g: H/PF/2013 RVP NAb EC50, BALB/c (header rows 82-83, data rows 84-87)
    for tp, aid, val in extract_series(df1, 83, list(range(1, 16)), [84, 85, 86, 87], [8, 12, 16, 20]):
        cargo = CARGO_POLYC if aid.startswith("C") else CARGO_ZIKV
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=cargo, model_type="BALB/c mouse", delivery_target="systemic (serum antibody)",
            route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
            value_name=f"ZIKV H/PF/2013 RVP neutralizing antibody EC50, BALB/c mice, week {tp} "
                       f"post-vaccination (Fig. 1g)",
            value=val, replicate_label=f"BALB1-{aid}",
            notes="Fig. 1g; RVP neutralization assay against ZIKV H/PF/2013. poly(C) controls not "
                  "measured at weeks 12/16/20 (absent from source table); some ZIKV animals missing at "
                  "individual weeks -- loaded exactly as tabulated, non-null cells only.",
        )

    # ---------------------------------------------------------------
    # 5. MOESM382 (Figure 2 source data) -- BALB/c viral challenge, two cohorts
    # ---------------------------------------------------------------
    df2 = read_sheet(F_FIG2)

    # 20-week/long-term challenge (BALB1 cohort, 5 poly(C) + 10 ZIKV) -- source file's own sub-table
    # heading calls this "Figure 2a"; see docstring DISCREPANCIES #3 re: apparent label swap vs. the
    # published main-text legend. Cited here by timepoint/cohort rather than committing to a panel letter.
    for tp in (0, 3, 7):
        row = {0: 6, 3: 7, 7: 8}[tp]
        ids = [df2.iat[5, c] for c in range(1, 16)]
        for c, aid in zip(range(1, 16), ids):
            cell = df2.iat[row, c]
            if pd.isna(cell):
                continue
            val, censored = censored_to_value(cell, LOD_MOUSE)
            cargo = CARGO_POLYC if aid.startswith("C") else CARGO_ZIKV
            note = ("Fig. 2 source data, 20-week/long-term challenge cohort (BALB1; source file's own "
                    "sub-table heading labels this 'Figure 2a', at odds with the published main-text "
                    "Fig. 2 legend -- see module docstring). Challenged via IV injection of 200 PFU ZIKV "
                    "PRVABC59 at week 20 post-vaccination.")
            if censored:
                note += f" Value is the qPCR limit of detection ({LOD_MOUSE:.0f} copies/ml, mouse) -- " \
                        f"printed as '<{LOD_MOUSE:.0f}' (below-LOD ceiling, not a real measured titre)."
            n_exp += insert_experiment(
                conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
                cargo_type=cargo, model_type="BALB/c mouse", delivery_target="systemic (plasma viremia)",
                route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
                value_name=f"ZIKV RNA copies/ml plasma, BALB/c mice (20-week/long-term challenge), day "
                           f"{tp} post-challenge",
                value=val, replicate_label=f"BALB1-{aid}", notes=note,
            )

    # 2-week/short-term challenge (BALB2 cohort, 9 poly(C) + 9 ZIKV) -- source file calls this "Figure 2b"
    for tp in (0, 3, 7):
        row = {0: 15, 3: 16, 7: 17}[tp]
        ids = [df2.iat[14, c] for c in range(1, 19)]
        for c, aid in zip(range(1, 19), ids):
            cell = df2.iat[row, c]
            if pd.isna(cell):
                continue
            val, censored = censored_to_value(cell, LOD_MOUSE)
            cargo = CARGO_POLYC if aid.startswith("C") else CARGO_ZIKV
            note = ("Fig. 2 source data, 2-week/short-term challenge cohort (BALB2, a separate 9+9 mouse "
                    "cohort not shared with BALB1; source file's own sub-table heading labels this "
                    "'Figure 2b', at odds with the published main-text Fig. 2 legend -- see module "
                    "docstring). Challenged via IV injection of 200 PFU ZIKV PRVABC59 at week 2 "
                    "post-vaccination.")
            if censored:
                note += f" Value is the qPCR limit of detection ({LOD_MOUSE:.0f} copies/ml, mouse) -- " \
                        f"printed as '<{LOD_MOUSE:.0f}' (below-LOD ceiling, not a real measured titre)."
            n_exp += insert_experiment(
                conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
                cargo_type=cargo, model_type="BALB/c mouse", delivery_target="systemic (plasma viremia)",
                route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
                value_name=f"ZIKV RNA copies/ml plasma, BALB/c mice (2-week/short-term challenge), day "
                           f"{tp} post-challenge",
                value=val, replicate_label=f"BALB2-{aid}", notes=note,
            )

    # ---------------------------------------------------------------
    # 6. MOESM384 (Figure 3 source data) -- macaque immunogenicity
    # ---------------------------------------------------------------
    df3 = read_sheet(F_FIG3)
    macaque_cols = list(range(1, 11))

    def macaque_id(v):
        return str(int(v))

    # Fig 3a: E-specific IgG endpoint dilution titer (header rows 5-6, data rows 7-11)
    for tp, aid, val in extract_series(df3, 6, macaque_cols, [7, 8, 9, 10, 11], [0, 2, 4, 9, 12]):
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=CARGO_ZIKV, model_type="rhesus macaque (Macaca mulatta)",
            delivery_target="systemic (serum antibody)", route_of_administration=MACAQUE_ROUTE,
            dose=MACAQUE_DOSE_BY_ID[aid], dose_unit=MACAQUE_DOSE_UNIT,
            value_name=f"ZIKV E-specific IgG endpoint dilution titer, rhesus macaque, week {tp} "
                       f"post-vaccination (Fig. 3a)",
            value=val, replicate_label=aid, notes="Fig. 3a; ELISA endpoint dilution titer.",
        )

    # Fig 3b: MEX I-44 FRNT NAb EC50 (header rows 18-19, data rows 20-24)
    for tp, aid, val in extract_series(df3, 19, macaque_cols, [20, 21, 22, 23, 24], [0, 2, 4, 9, 12]):
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=CARGO_ZIKV, model_type="rhesus macaque (Macaca mulatta)",
            delivery_target="systemic (serum antibody)", route_of_administration=MACAQUE_ROUTE,
            dose=MACAQUE_DOSE_BY_ID[aid], dose_unit=MACAQUE_DOSE_UNIT,
            value_name=f"ZIKV MEX I-44 FRNT neutralizing antibody EC50, rhesus macaque, week {tp} "
                       f"post-vaccination (Fig. 3b)",
            value=val, replicate_label=aid,
            notes="Fig. 3b; focus-reduction neutralization test against ZIKV MEX I-44 (Asian lineage, "
                  "Mexico 2016) -- distinct assay/strain from Ext. Data Fig. 4a's MR-766 PRNT.",
        )

    # Fig 3c: H/PF/2013 RVP NAb EC50 (header rows 31-32, data rows 33-35)
    for tp, aid, val in extract_series(df3, 32, macaque_cols, [33, 34, 35], [0, 2, 4]):
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=CARGO_ZIKV, model_type="rhesus macaque (Macaca mulatta)",
            delivery_target="systemic (serum antibody)", route_of_administration=MACAQUE_ROUTE,
            dose=MACAQUE_DOSE_BY_ID[aid], dose_unit=MACAQUE_DOSE_UNIT,
            value_name=f"ZIKV H/PF/2013 RVP neutralizing antibody EC50, rhesus macaque, week {tp} "
                       f"post-vaccination (Fig. 3c)",
            value=val, replicate_label=aid,
            notes="Fig. 3c; RVP neutralization assay against ZIKV H/PF/2013 (the vaccine's own encoded "
                  "antigen strain) -- distinct assay/strain from Ext. Data Fig. 4b's MR-766 RVP. No "
                  "week 9/12 rows exist for this assay.",
        )

    # ---------------------------------------------------------------
    # 7. MOESM386 (Figure 4 source data) -- macaque viral challenge
    # ---------------------------------------------------------------
    df4 = read_sheet(F_FIG4)
    day_cols = {1: 2, 3: 3, 5: 4, 7: 5}
    group_ffill = None
    for r in range(6, 17):
        g = df4.iat[r, 0]
        if pd.notna(g):
            group_ffill = g
        aid = str(df4.iat[r, 1]).strip()
        is_control = aid in FIG4_CONTROL_IDS
        for day, col in day_cols.items():
            cell = df4.iat[r, col]
            if pd.isna(cell):
                continue
            val, censored = censored_to_value(cell, LOD_MACAQUE)
            note = (f"Fig. 4; subcutaneous challenge with 10^4 TCID50 ZIKV PRVABC59 at week 5 "
                     f"post-vaccination (group: {group_ffill}).")
            if censored:
                note += f" Value is the qPCR limit of detection ({LOD_MACAQUE:.0f} copies/ml, macaque) " \
                        f"-- printed as '<{LOD_MACAQUE:.0f}' (below-LOD ceiling, not a real measured titre)."
            if aid == "150796" and day == 3 and not censored:
                note += (" This is the single 'low and transient viral blip' in a vaccinated animal "
                          "described in the main text, 'representing a 99% reduction in peak viraemia "
                          "compared to unvaccinated animals'.")
            if is_control:
                n_exp += insert_experiment(
                    conn, dry_run, formulation_id=None, source_dataset=DATASET_ID, publication_id=pub_id,
                    cargo_type=CARGO_NONE, model_type="rhesus macaque (Macaca mulatta)",
                    delivery_target="systemic (plasma viremia)", route_of_administration=None,
                    dose=None, dose_unit=None,
                    value_name=f"ZIKV RNA copies/ml plasma, rhesus macaque (unvaccinated challenge "
                               f"control), day {day} post-challenge (Fig. 4)",
                    value=val, replicate_label=aid, notes=note,
                )
            else:
                n_exp += insert_experiment(
                    conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
                    cargo_type=CARGO_ZIKV, model_type="rhesus macaque (Macaca mulatta)",
                    delivery_target="systemic (plasma viremia)", route_of_administration=MACAQUE_ROUTE,
                    dose=MACAQUE_DOSE_BY_ID[aid], dose_unit=MACAQUE_DOSE_UNIT,
                    value_name=f"ZIKV RNA copies/ml plasma, vaccinated rhesus macaque, day {day} "
                               f"post-challenge (Fig. 4)",
                    value=val, replicate_label=aid, notes=note,
                )

    # ---------------------------------------------------------------
    # 8. MOESM387 (Ext. Data Fig. 2) -- mouse CD4 T cell polyfunctionality
    # ---------------------------------------------------------------
    df_edf2 = read_sheet(F_EDF2)
    combo_cols = {
        2: ("G+T+2+", "IFNgamma+/TNFalpha+/IL-2+ triple-positive"),
        3: ("G+T-2+", "IFNgamma+/TNFalpha-/IL-2+ double-positive"),
        4: ("G+T+2-", "IFNgamma+/TNFalpha+/IL-2- double-positive"),
        5: ("G+T-2-", "IFNgamma-only positive"),
        6: ("G-T+2+", "TNFalpha+/IL-2+ double-positive (IFNgamma-negative)"),
        7: ("G-T-2+", "IL-2-only positive"),
        8: ("G-T+2-", "TNFalpha-only positive"),
    }
    group_ffill = None
    for r in range(4, 16):
        g = df_edf2.iat[r, 0]
        if pd.notna(g):
            group_ffill = g
        aid = df_edf2.iat[r, 1]
        cargo = CARGO_POLYC if group_ffill == "polyC" else CARGO_ZIKV
        for c, (code, desc) in combo_cols.items():
            val = df_edf2.iat[r, c]
            if pd.isna(val):
                continue
            n_exp += insert_experiment(
                conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
                cargo_type=cargo, model_type="C57BL/6 mouse",
                delivery_target="systemic (splenocyte intracellular cytokine staining)",
                route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
                value_name=f"CD4 T cell polyfunctionality, {desc} ({code}), % of CD4 T cells, week 2 "
                           f"post-vaccination (Ext. Data Fig. 2)",
                value=float(val), replicate_label=f"C57BL6-{aid}",
                notes="Ext. Data Fig. 2; Boolean-gated cytokine-combination analysis (SPICE), same "
                      "C57BL/6 cohort as Fig. 1a/1b/1c/1d. G=IFN-gamma, T=TNF-alpha, 2=IL-2 per the "
                      "source file's own key. 0% values are real (combination not observed in that "
                      "animal's CD4 T cells), not missing data.",
            )

    # ---------------------------------------------------------------
    # 9. MOESM388 (Ext. Data Fig. 3) -- mouse IgG concentration (ug/ml)
    # ---------------------------------------------------------------
    df_edf3 = read_sheet(F_EDF3)

    # Ext Data Fig 3a: C57BL/6 (header rows 6-7, data rows 8-11)
    for tp, aid, val in extract_series(df_edf3, 7, list(range(1, 13)), [8, 9, 10, 11], [2, 4, 8, 12]):
        cargo = CARGO_POLYC if aid.startswith("C") else CARGO_ZIKV
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=cargo, model_type="C57BL/6 mouse", delivery_target="systemic (serum antibody)",
            route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
            value_name=f"ZIKV E-specific IgG concentration, ug/ml, C57BL/6 mice, week {tp} "
                       f"post-vaccination (Ext. Data Fig. 3a)",
            value=val, replicate_label=f"C57BL6-{aid}",
            notes="Ext. Data Fig. 3a; absolute IgG concentration (ELISA, mouse monoclonal NR-4747 "
                  "standard) -- a distinct value_name/unit from Fig. 1b's endpoint-dilution titer on the "
                  "same animals/weeks, not redundant with it.",
        )

    # Ext Data Fig 3b: BALB/c (header rows 18-19, data rows 20-25)
    for tp, aid, val in extract_series(df_edf3, 19, list(range(1, 16)), [20, 21, 22, 23, 24, 25],
                                        [2, 4, 8, 12, 16, 20]):
        cargo = CARGO_POLYC if aid.startswith("C") else CARGO_ZIKV
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=cargo, model_type="BALB/c mouse", delivery_target="systemic (serum antibody)",
            route_of_administration=MOUSE_ROUTE, dose=MOUSE_DOSE, dose_unit=MOUSE_DOSE_UNIT,
            value_name=f"ZIKV E-specific IgG concentration, ug/ml, BALB/c mice, week {tp} "
                       f"post-vaccination (Ext. Data Fig. 3b)",
            value=val, replicate_label=f"BALB1-{aid}",
            notes="Ext. Data Fig. 3b; absolute IgG concentration (ELISA, mouse monoclonal NR-4747 "
                  "standard). This cohort's concentration assay covers weeks 2,4,8,12,16,20 (more "
                  "timepoints than Fig. 1e's endpoint-dilution titer on the same cohort, which only has "
                  "weeks 2,4,8,20).",
        )

    # ---------------------------------------------------------------
    # 10. MOESM389 (Ext. Data Fig. 4) -- macaque MR-766 PRNT/RVP
    # ---------------------------------------------------------------
    df_edf4 = read_sheet(F_EDF4)

    # Ext Data Fig 4a: MR-766 PRNT (header rows 5-6, data rows 7-9)
    for tp, aid, val in extract_series(df_edf4, 6, macaque_cols, [7, 8, 9], [0, 2, 4]):
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=CARGO_ZIKV, model_type="rhesus macaque (Macaca mulatta)",
            delivery_target="systemic (serum antibody)", route_of_administration=MACAQUE_ROUTE,
            dose=MACAQUE_DOSE_BY_ID[aid], dose_unit=MACAQUE_DOSE_UNIT,
            value_name=f"ZIKV MR-766 PRNT neutralizing antibody EC50, rhesus macaque, week {tp} "
                       f"post-vaccination (Ext. Data Fig. 4a)",
            value=val, replicate_label=aid,
            notes="Ext. Data Fig. 4a; plaque-reduction neutralization test against ZIKV MR-766 (African "
                  "lineage) -- distinct assay/strain from Fig. 3b's MEX I-44 FRNT.",
        )

    # Ext Data Fig 4b: MR-766 RVP (header rows 16-17, data rows 18-19)
    for tp, aid, val in extract_series(df_edf4, 17, macaque_cols, [18, 19], [0, 4]):
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=CARGO_ZIKV, model_type="rhesus macaque (Macaca mulatta)",
            delivery_target="systemic (serum antibody)", route_of_administration=MACAQUE_ROUTE,
            dose=MACAQUE_DOSE_BY_ID[aid], dose_unit=MACAQUE_DOSE_UNIT,
            value_name=f"ZIKV MR-766 RVP neutralizing antibody EC50, rhesus macaque, week {tp} "
                       f"post-vaccination (Ext. Data Fig. 4b)",
            value=val, replicate_label=aid,
            notes="Ext. Data Fig. 4b; RVP neutralization assay against ZIKV MR-766 -- distinct "
                  "assay/strain from Fig. 3c's H/PF/2013 RVP. No week-2 row for this assay.",
        )

    # ---------------------------------------------------------------
    print(f"\nLipids: 4 (ionizable stub, phosphatidylcholine stub, PEG-lipid stub, cholesterol)")
    print(f"Formulations: 1 ({FORMULATION_ID})")
    print(f"physicochemical_measurements rows inserted/would-insert: 1")
    print(f"Experiment rows inserted/would-insert: {n_exp}")

    if args.commit:
        conn.commit()
        print("\nCommitted.")
    else:
        conn.rollback()
        print("\nDry run -- no changes made. Re-run with --commit to apply.")

    conn.close()


if __name__ == "__main__":
    main()