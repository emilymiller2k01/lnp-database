#!/usr/bin/env python3
"""
47_load_li2024_119-23_4crlipid.py

Loader for Li, Raji, Gordon et al. 2024 (Nature Materials 23, 1002-1008),
"Accelerating ionizable lipid discovery for mRNA delivery using machine
learning and combinatorial chemistry." DOI 10.1038/s41563-024-01867-3.
MIT/Anderson lab paper describing a four-component reaction (4CR, Ugi-type)
combinatorial platform for ionizable lipids, screened at 384 then 200 lipids,
then ML-narrowed to a winning lead lipid, "119-23".

SCOPE (precise/printed data only -- no chart-estimated values). This is a
DELIBERATELY NARROW load relative to this dataset's other 4CR/combinatorial
lipid-library papers (e.g. Xue 2024, Jayaraman 2012) -- see EXCLUDED section
below for why. Only two things met the bar:
  1. Lead lipid 119-23 -- fully characterized in the SI (drawn structure +
     QTOF-HRMS: calcd for C58H106N3O4+ [M+H]+ 908.81833, found 908.8183;
     full 1H/13C NMR) -- plus its 8 tail-modified structural analogues from
     Supplementary Fig. 4 (structures explicitly drawn, not individually
     re-characterized by MS/NMR in the SI). All 9 are loaded as real,
     RDKit-parsed `lipids` rows. See SMILES DERIVATION METHODOLOGY below.
  2. Supplementary Fig. 9's clean printed physicochemical table: diameter,
     PDI, and encapsulation efficiency (EE%) for 119-23, MC3, and SM102, each
     in both the classic four-component and lung-targeted SORT five-component
     formulation -- 6 precise rows, no chart-reading involved.
  No `experiments` (efficacy) rows are loaded at all in this pass -- see
  EXCLUDED below.

DELIBERATELY EXCLUDED (the great majority of this paper's figures):
  - The first (384-lipid, Fig. 2b-c) and second (200-lipid, Fig. 2j-k)
    combinatorial libraries: only heatmaps of RLU fold-change are shown, no
    printed per-lipid values -- can't transcribe color intensity as a number.
  - Batch in vivo screening (Fig. 2d-i): exact ROI values ARE printed
    directly in the figure caption text (e.g. "ROI1, 1.249e8; ROI2,
    3.174e7; ..."), but each value is for a POOLED BATCH of LNPs sharing one
    tail-1 or tail-2 or linker building block (grouped screening, not
    individual-lipid data) -- this database's `formulations` table has a
    single `ionizable_lipid_id` slot and no representation for a pooled
    batch of many distinct, mostly-structurally-undisclosed lipids, so this
    is skipped entirely (same reasoning as Figure 6 in the Jayaraman 2012
    loader for an unrelated but structurally analogous reason).
  - Supplementary Fig. 1 (16 ML-selected lipids + SM102/MC3 benchmarks,
    individual IM-injection ROI values annotated directly on each image --
    precise, printed, per-lipid data): the ROI numbers are real and precise,
    but the paper discloses the actual chemical STRUCTURE for only ONE of
    those 16 lipids (119-23 itself) -- the other 15 (119-6, 1110-6, 1110-23,
    169-6, 169-23, 1610-6, 1610-23, 569-6, 569-23, 519-6, 519-23, 5110-6,
    5110-23, 5610-6, 5610-23) are never structurally resolved in either the
    main text or SI, only named. Loading a `lipids` row with no real SMILES
    would break this database's "every lipid has a verified structure"
    convention, so this entire figure (including the one 119-23 data point
    embedded in it) is skipped in this pass rather than cherry-picking.
  - Supplementary Fig. 5 (muscle luminescence for 119-23 + its 8 tail
    variants): scatter dot plot, no printed values, only "average of n=2"
    stated in the caption with no numbers -- chart-only, excluded.
  - Main-text Fig. 4e-k (muscle/spleen/lung flux vs MC3/SM102, serum hEPO,
    lung dose-response, tdTomato% by immune-cell type) and Supplementary
    Fig. 6-8 (representative IVIS images) and Supplementary Fig. 7 (hEPO
    scatter plot): all bar charts / dose-response curves / scatter plots
    with only p-values printed (e.g. "P=0.0024", "P=0.0393") -- the
    underlying means are never given as numbers, and no Source Data file
    was provided alongside the two PDFs used for this load (Nature
    Materials papers typically ship a separate Source Data spreadalsheet;
    if that becomes available, this would be the first place to look for a
    follow-up load).
  - The ML methodology itself (XGBoost/random-forest/logistic-regression
    training, molecular descriptors, ROC/PR curves, feature importances) --
    not physical/biological data about a lipid or formulation, doesn't fit
    this schema.

SMILES DERIVATION METHODOLOGY:
  119-23 synthesis (SI p.7): a one-pot Ugi four-component reaction (4CR) of
    - aldehyde: 6-oxohexyl oleate (oleic acid esterified to 6-oxohexan-1-ol,
      i.e. oleate-O-(CH2)5-CHO)
    - amine: N1,N1-dimethylpropane-1,3-diamine ((CH3)2N-(CH2)3-NH2, reacts
      via its primary amine)
    - acid: oleic acid
    - isocyanide: 1-adamantyl isocyanide
  giving the classic Ugi product R3-C(=O)-N(R2)-CH(R1)-C(=O)-NH-R4, i.e.:
    oleoyl-C(=O)-N((CH2)3NMe2)-CH((CH2)5-O-C(=O)-oleoyl)-C(=O)-NH-(1-adamantyl)
  This matches the SI's own IUPAC name for 119-23 exactly: "7-(((3s,5s,7s)-
  adamantan-1-yl)amino)-6-(N-(3-(dimethylamino)propyl)oleamido)-7-oxoheptyl
  oleate" (the 7-carbon "heptyl" backbone = the aldehyde's original C1-C6
  plus the new Ugi carbonyl carbon C7; "6-...oleamido" = the amine-derived N
  substituted with the acid-derived oleoyl amide at the aldehyde's old
  carbonyl carbon C6; "7-oxo...adamantan-1-yl amino" = the new C7 amide to
  the isocyanide-derived adamantyl).
  Built and RDKit-parsed as C58H105N3O4, exact mass 907.8105 -> [M+H]+ calc
  908.8178, matching the SI's printed "calcd 908.81833, found 908.8183" to
  within RDKit's default atomic-mass precision. Formula also matches the
  SI's own stated "Chemical Formula: C58H105N3O4" on the annotated NMR
  spectra (SI pp.10-11).

  8 tail variants (Supplementary Fig. 4, "Structures of eight 119-23 lipid
  variants were designed by varying the lipid tail length and the number of
  unsaturated bonds in lipid tails"): structures only, no individual
  synthesis/HRMS given in the SI. Read directly off a 900 dpi re-render of
  SI p.15 (green=amide/acid-derived tail, blue=ester/aldehyde-derived tail
  in the figure's own color key):
    - 119-23-C11, -C13, -C15, -C16, -C18: only the ESTER tail (blue, i.e.
      the acid used to make the aldehyde reagent) is shortened/lengthened to
      a plain SATURATED straight-chain acid of the stated total carbon
      count (undecanoic/tridecanoic/pentadecanoic/palmitic/stearic acid);
      the AMIDE tail (green, i.e. the acid used directly in the Ugi
      reaction) stays oleic acid, unchanged, confirmed by the green tail's
      drawn kink being pixel-identical across all 6 of these rows.
    - 119-23-C12unsaturated: ester tail is a C12 MONOUNSATURATED acid.
      Double-bond position was determined by careful vertex-by-vertex
      counting on a 900 dpi crop of the drawn structure (13 total ring/
      chain vertices from terminal methyl to the ester carbonyl carbon,
      double bond falling between the 5th and 6th carbon counting from the
      carbonyl) -- i.e. (5Z)-dodec-5-enoic acid. This is the one structure
      in this whole load with no textual cross-check available (no IUPAC
      name or reagent list entry for it anywhere in the SI, unlike the
      other 7 variants where the carbon-count label itself is confirmation)
      -- flagged here as the single lowest-confidence structure in this
      script; double-bond geometry (Z) assumed by analogy to the
      identically-drawn "flat kink" used for every other cis alkene in this
      same figure (oleic Delta9, linoleic Delta9,12, linolenic
      Delta9,12,15 -- all drawn with the same convention).
    - 119-23-linoleic, -linolenic: BOTH the ester AND amide tails switch
      together to linoleic acid (9Z,12Z-octadecadienoic, C18:2) or
      alpha-linolenic acid (9Z,12Z,15Z-octadecatrienoic, C18:3)
      respectively, replacing oleic acid entirely in both positions --
      confirmed visually (both blue and green tails show the same number of
      kinks in each of these two rows, 2 and 3 respectively), which is also
      the chemically coherent reading (these are well-known natural fatty
      acids, unlike the ad hoc C11/C12/C13/C15/C16/C18 SAR series).
  All 9 structures were built programmatically from shared acid/adamantyl
  fragments (never hand-typed as one long literal), RDKit-parsed
  successfully, confirmed pairwise-unique, and formula-differences between
  variants were hand-checked for internal consistency (e.g. 119-23-C11 vs
  119-23: losing 7 carbons off the C18:1 ester tail down to a C11:0 tail
  gives C51H93N3O4 vs C58H105N3O4 -- exactly -7 C/-12 H, i.e. -7 CH2 minus
  the one C1=C2 double bond's "missing" 2 H being removed along with those 7
  carbons; each extra double bond in the linoleic/linolenic variants costs
  exactly 2 H per double bond as expected).

  SM-102 (benchmark lipid, needed for the Supplementary Fig. 9 phys-chem
  table): NOT given a structure anywhere in this paper (used only by name).
  Built from its published IUPAC name, "heptadecan-9-yl 8-{(2-hydroxyethyl)
  [6-oxo-6-(undecyloxy)hexyl]amino}octanoate" (CAS 2089251-47-6), and
  independently verified against PubChem CID 126697616 and Wikipedia, both
  of which give molecular formula C44H87NO5 -- matching this script's
  RDKit-computed formula for the constructed SMILES exactly. (Note: some
  secondary sources circulating online misquote SM-102 as C39H79NO4/MW~594;
  that figure was checked against PubChem/Wikipedia and rejected as wrong
  before writing this script.)

  MC3 (DLin-MC3-DMA) SMILES is built identically to SMI[16] in
  load_jayaraman2012_dlinmc3dma.py so that get_or_create_lipid's
  canonical_smiles dedup naturally reuses that existing row rather than
  inserting a duplicate. DSPC, cholesterol, and DOPE SMILES are likewise
  reused verbatim from the existing loaders' constants for the same reason.
  DOTAP (needed for the SORT formulations) is reused from
  load_xue2024_cad_lipids.py's DOTAP_SMILES constant.

FORMULATION COMPOSITIONS:
  MC3 and SM102 "classic" four-component formulations: ionizable lipid :
    DSPC : cholesterol : DMPE-PEG2000 = 50 : 10 : 38.5 : 1.5 mol%, printed
    verbatim in Methods ("Benchmark lipids (MC3, C12-200 and SM102) were
    prepared into LNPs with helper lipids according to their published
    formulations (MC3 and SM102 with a 50:10:38.5:1.5 molar ratio...").
  MC3 and SM102 "SORT" five-component formulations: Methods states SORT
    LNPs are prepared identically to the classic formulation "with the
    addition of DOTAP in the lipid phase to a final molar proportion of 50%
    in that phase" -- i.e. DOTAP added at 50% of the total final lipid
    phase, with the other 50% distributed in the ORIGINAL classic-
    formulation ratios. For the 50:10:38.5:1.5 base this gives DOTAP :
    ionizable : DSPC : cholesterol : PEG-lipid = 50 : 25 : 5 : 19.25 : 0.75
    mol% (same arithmetic, and the same resulting ratio, independently
    computed for the analogous MC3/DOTAP SORT comparator in
    load_xue2024_cad_lipids.py).
  119-23's OWN classic and SORT formulations: composition left NULL in this
    load. The in vitro HTS recipe (Methods) states only the mass amounts of
    the three non-ionizable components added per well (34.0 ug DOPE, 51.4 ug
    cholesterol, 19.2 ug DMPE-PEG2k) -- not the ionizable lipid's own mass
    (which depends on per-lipid reaction yield, never reported) -- and the
    final published 119-23 formulation was further adjusted by a JMP
    Design-of-Experiments optimization (Supplementary Fig. 2) that is only
    reported as a qualitative effects plot (increased cholesterol / reduced
    PEG-lipid improve transfection) with relative +/-20% deviations from an
    unstated numeric baseline -- no absolute final mol% is printed anywhere
    in the main text or SI. Helper lipid is DOPE (not DSPC, unlike the MC3/
    SM102 benchmarks) per that same HTS recipe.

DATA QUIRKS:
  - Supplementary Fig. 9's table gives asymmetric-looking SDs (e.g.
    "88 +/- 0.01" for 119-23 SORT diameter) -- transcribed exactly as
    printed, not rounded or "corrected".
  - "119-23 (SORT)" EE% (86.4) is LOWER than plain "119-23" EE% (85.6) by
    less than the classic-vs-SORT gap seen for MC3 (95.6 -> 80.2) or SM102
    (94 -> 94.2, i.e. barely changed) -- printed as-is, no attempt to
    reconcile the inconsistent direction/magnitude of the SORT effect
    across the three lipids.
"""

import argparse
import sqlite3
import sys


DATASET_ID = "Li2024_119-23_4CR-MLlipid"
DOI = "10.1038/s41563-024-01867-3"


# =====================================================================
# SMILES construction
# =====================================================================

ADAMANTYL = "C12CC3CC(CC(C3)C1)C2"          # 1-adamantyl, attachment = first atom

OLEOYL_AMIDE = "CCCCCCCC/C=C\\CCCCCCCC(=O)"  # C18:1 (9Z) acyl, written terminal-first (amide side)
OLEATE_ESTER_ACYL = "C(=O)CCCCCCC/C=C\\CCCCCCCC"  # C18:1 (9Z) acyl, written carbonyl-first (ester side)

# ester-side (carbonyl-first) acyl fragments for the plain chain-length/saturation SAR series
# (amide/acid tail stays oleic acid, unchanged, for all six of these)
TAIL_ACID_ESTER = {
    "C11": "C(=O)" + "C" * 10,                       # undecanoic acid, C11:0
    "C12unsat": "C(=O)CCC/C=C\\CCCCCC",              # (5Z)-dodec-5-enoic acid, C12:1 (see docstring)
    "C13": "C(=O)" + "C" * 12,                       # tridecanoic acid, C13:0
    "C15": "C(=O)" + "C" * 14,                       # pentadecanoic acid, C15:0
    "C16": "C(=O)" + "C" * 15,                       # palmitic acid, C16:0
    "C18": "C(=O)" + "C" * 17,                       # stearic acid, C18:0
}

# linoleic/linolenic variants: BOTH tails switch acid together (see docstring)
LINOLEIC_AMIDE = "CCCCC/C=C\\C/C=C\\CCCCCCCC(=O)"          # linoleic acid, terminal-first
LINOLEIC_ESTER = "C(=O)CCCCCCC/C=C\\C/C=C\\CCCCC"           # linoleic acid, carbonyl-first
LINOLENIC_AMIDE = "CC/C=C\\C/C=C\\C/C=C\\CCCCCCCC(=O)"      # alpha-linolenic acid, terminal-first
LINOLENIC_ESTER = "C(=O)CCCCCCC/C=C\\C/C=C\\C/C=C\\CC"      # alpha-linolenic acid, carbonyl-first


def build_119_23_family(amide_acyl, ester_acyl):
    """Ugi 4CR scaffold: amide_acyl-N(CH2CH2CH2NMe2)-CH(ester-tail)-C(=O)NH-adamantyl."""
    return f"{amide_acyl}N(CCCN(C)C)C(CCCCCO{ester_acyl})C(=O)N{ADAMANTYL}"


LIPID_SMILES = {"119-23": build_119_23_family(OLEOYL_AMIDE, OLEATE_ESTER_ACYL)}
for _code, _ester in TAIL_ACID_ESTER.items():
    LIPID_SMILES[f"119-23-{_code}"] = build_119_23_family(OLEOYL_AMIDE, _ester)
LIPID_SMILES["119-23-linoleic"] = build_119_23_family(LINOLEIC_AMIDE, LINOLEIC_ESTER)
LIPID_SMILES["119-23-linolenic"] = build_119_23_family(LINOLENIC_AMIDE, LINOLENIC_ESTER)

LIPID_NOTES = {
    "119-23": "Lead compound. QTOF-HRMS calcd for C58H106N3O4+ [M+H]+ 908.81833, found 908.8183 "
              "(SI p.7); full 1H/13C NMR (SI pp.10-11, 'Chemical Formula: C58H105N3O4' annotated on "
              "spectra). Selected by the paper's ML/4CR screen as the top-performing novel ionizable "
              "lipid across muscle, liver, spleen and lung mRNA delivery vs MC3/SM102 benchmarks.",
    "119-23-C11": "Supplementary Fig. 4 tail variant: ester tail shortened to undecanoic acid (C11:0), "
                  "amide tail unchanged (oleic acid). Structure only, no individual HRMS/NMR in SI.",
    "119-23-C12unsat": "Supplementary Fig. 4 tail variant: ester tail = (5Z)-dodec-5-enoic acid (C12:1), "
                       "amide tail unchanged (oleic acid). Double-bond position read by careful vertex "
                       "counting on the drawn structure -- no textual/HRMS cross-check available in SI "
                       "for this one variant; see module docstring SMILES DERIVATION section.",
    "119-23-C13": "Supplementary Fig. 4 tail variant: ester tail = tridecanoic acid (C13:0), amide tail "
                  "unchanged (oleic acid). Structure only, no individual HRMS/NMR in SI.",
    "119-23-C15": "Supplementary Fig. 4 tail variant: ester tail = pentadecanoic acid (C15:0), amide "
                  "tail unchanged (oleic acid). Structure only, no individual HRMS/NMR in SI.",
    "119-23-C16": "Supplementary Fig. 4 tail variant: ester tail = palmitic acid (C16:0), amide tail "
                  "unchanged (oleic acid). Structure only, no individual HRMS/NMR in SI.",
    "119-23-C18": "Supplementary Fig. 4 tail variant: ester tail = stearic acid (C18:0), amide tail "
                  "unchanged (oleic acid). Structure only, no individual HRMS/NMR in SI.",
    "119-23-linoleic": "Supplementary Fig. 4 tail variant: BOTH ester and amide tails = linoleic acid "
                       "(9Z,12Z-octadecadienoic, C18:2), replacing oleic acid entirely. Structure only, "
                       "no individual HRMS/NMR in SI.",
    "119-23-linolenic": "Supplementary Fig. 4 tail variant: BOTH ester and amide tails = alpha-linolenic "
                        "acid (9Z,12Z,15Z-octadecatrienoic, C18:3), replacing oleic acid entirely. "
                        "Structure only, no individual HRMS/NMR in SI.",
}

# Benchmark / helper lipids -- reused verbatim from prior loaders' constants for dedup consistency
_LIN = "CCCCCCCC/C=C\\C/C=C\\CCCCC"                      # 18C linoleyl (9Z,12Z), attach via C1
_DLINMEOH_O = f"OC({_LIN})({_LIN})"                       # DLin-MeOH ester linkage: -O-CH(LIN)(LIN)
MC3_SMILES = f"CN(C)CCCC(=O){_DLINMEOH_O}"                # DLin-MC3-DMA, identical to Jayaraman2012 SMI[16]

# heptadecan-9-yl 8-{(2-hydroxyethyl)[6-oxo-6-(undecyloxy)hexyl]amino}octanoate, CAS 2089251-47-6.
# Verified against PubChem CID 126697616 and Wikipedia (both: C44H87NO5) -- see docstring.
SM102_SMILES = "CCCCCCCCC(CCCCCCCC)OC(=O)CCCCCCCN(CCO)CCCCCC(=O)OCCCCCCCCCCC"

DSPC_SMILES = "CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC"
CHOLESTEROL_SMILES = "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"
DOPE_SMILES = "CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC"
DOTAP_SMILES = "CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)[N+](C)(C)C"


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


# =====================================================================
# Main
# =====================================================================

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--dry-run", action="store_true")
    group.add_argument("--commit", action="store_true")
    args = ap.parse_args()
    dry_run = args.dry_run

    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors
    except ImportError:
        print("ERROR: RDKit is required to canonicalize/validate SMILES for this loader.")
        sys.exit(1)

    conn = sqlite3.connect(args.db)
    conn.executescript(SCHEMA_SQL)

    print(f"=== {'DRY RUN' if dry_run else 'COMMIT'} mode ===\n")

    # 1. source_datasets + publications
    get_or_create_source_dataset(
        conn, DATASET_ID,
        "Li, Raji, Gordon et al. 2024 -- ML/4CR ionizable lipid discovery paper (lead lipid 119-23)",
        "papers/li2024/s41563024018673.pdf + supplementary 41563_2024_1867_MOESM1_ESM.pdf", "pdf",
        "Precise/printed data only, deliberately narrow scope: lead lipid 119-23 (full HRMS/NMR "
        "characterization) plus its 8 Supplementary Fig. 4 tail-length/unsaturation structural "
        "analogues (9 real, RDKit-verified lipid structures total), and the clean printed "
        "physicochemical table from Supplementary Fig. 9 (diameter/PDI/EE% for 119-23, MC3 and SM102, "
        "each in classic four-component and lung-targeted SORT five-component formulations, 6 rows). "
        "The two initial combinatorial libraries (384 and 200 lipids, heatmap-only), the batch in vivo "
        "screen (Fig. 2d-i, precise ROI values but pooled across many structurally-undisclosed lipids), "
        "Supplementary Fig. 1 (16 ML-selected lipids with precise per-lipid ROI data but only 1 of the "
        "16 has a disclosed structure), and essentially all of the headline comparative efficacy data "
        "(Fig. 4e-k: muscle/spleen/lung flux, hEPO, tdTomato% by immune-cell type -- bar charts/dose- "
        "response curves with only p-values printed, no source data file available) are deliberately "
        "excluded. See module docstring for the full SMILES-derivation methodology (including the one "
        "variant, 119-23-C12unsaturated, whose double-bond position has no textual cross-check and was "
        "determined by careful pixel/vertex counting) and formulation-composition sourcing.",
        dry_run,
    )
    pub_id = get_or_create_publication(
        conn, DOI, "Accelerating ionizable lipid discovery for mRNA delivery using machine learning "
                   "and combinatorial chemistry",
        "Nature Materials", 2024,
        "Li B, Raji IO, Gordon AGR, Sun L, Raimondo TM, Oladimeji FA, Jiang AY, Varley A, Langer RS, "
        "Anderson DG",
        "https://doi.org/10.1038/s41563-024-01867-3",
        dry_run,
    )

    # 2. Lipids: 119-23 + 8 tail variants
    lipid_ids = {}
    for name, smi in LIPID_SMILES.items():
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"ERROR: failed to parse constructed SMILES for {name}: {smi}")
            conn.close()
            return
        canon = Chem.MolToSmiles(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        ik = Chem.MolToInchiKey(mol)
        lipid_ids[name] = get_or_create_lipid(
            conn, canon, smi, name, "ionizable", f"Li2024-{name}",
            mw, ik, DATASET_ID, dry_run,
        )

    # Benchmark ionizable lipids + helper/sterol/PEG/cationic lipids
    for name, smi, lclass in (
        ("MC3", MC3_SMILES, "ionizable"),
        ("SM102", SM102_SMILES, "ionizable"),
        ("DSPC", DSPC_SMILES, "helper (phosphatidylcholine)"),
        ("DOPE", DOPE_SMILES, "helper (phosphatidylethanolamine)"),
        ("Cholesterol", CHOLESTEROL_SMILES, "sterol"),
        ("DOTAP", DOTAP_SMILES, "cationic (SORT fifth component)"),
    ):
        mol = Chem.MolFromSmiles(smi)
        canon = Chem.MolToSmiles(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        ik = Chem.MolToInchiKey(mol)
        lipid_ids[name] = get_or_create_lipid(conn, canon, smi, name, lclass, name, mw, ik, DATASET_ID, dry_run)

    # DMPE-PEG2000: polydisperse, name-only stub (same convention as prior loaders' PEG-lipid stubs)
    lipid_ids["DMPE-PEG2000"] = get_or_create_lipid(
        conn, None, "", "1,2-dimyristoyl-sn-glycero-3-phosphoethanolamine-N-[methoxy(polyethylene "
                        "glycol)-2000] (DMPE-PEG2000)",
        "peg", "DMPE-PEG2000", 2744.0, None, DATASET_ID, dry_run,
    )

    if not dry_run and any(v is None for v in lipid_ids.values()):
        print("ERROR: failed to resolve one or more lipid rows.")
        conn.close()
        return

    # 3. Formulations: 119-23/MC3/SM102 x classic-4-component/SORT-5-component (6 total)
    SORT_NOTE = (" SORT five-component: Methods states these LNPs are 'prepared identically to DSPC/DOPE "
                 "LNPs for i.v. experiments, with the addition of DOTAP in the lipid phase to a final "
                 "molar proportion of 50% in that phase' -- i.e. DOTAP at 50 mol% of the total lipid "
                 "phase, remaining 50% distributed in the original classic-formulation ratio.")

    fids = {}

    fids["119-23_classic"] = get_or_create_formulation(
        conn, "Li2024_119-23_classic4comp", DATASET_ID, pub_id,
        lipid_ids["119-23"], lipid_ids["DOPE"], lipid_ids["DMPE-PEG2000"], lipid_ids["Cholesterol"], None,
        None, None, None, None, None,
        "microfluidic mixing (HTS 4CR crude-lipid + DOPE/cholesterol/DMPE-PEG2k, ethanol/aqueous), "
        "dialysed against PBS",
        None, "PBS",
        "Classic four-component 119-23 LNP. Exact final molar ratio NOT numerically disclosed in main "
        "text or SI (only the HTS per-well mass recipe -- 34.0 ug DOPE : 51.4 ug cholesterol : 19.2 ug "
        "DMPE-PEG2k -- and a qualitative JMP DOE optimization result: increased cholesterol / decreased "
        "DMPE-PEG2k improve transfection, Supplementary Fig. 2). Composition fields left NULL rather "
        "than guessed; see module docstring FORMULATION COMPOSITIONS section.",
        dry_run,
    )
    fids["119-23_sort"] = get_or_create_formulation(
        conn, "Li2024_119-23_SORT", DATASET_ID, pub_id,
        lipid_ids["119-23"], lipid_ids["DOPE"], lipid_ids["DMPE-PEG2000"], lipid_ids["Cholesterol"],
        lipid_ids["DOTAP"],
        None, None, None, None, None,
        "microfluidic mixing, lung-targeted SORT (DOTAP added to classic 4-component mix)", None, "PBS",
        "Lung-targeted SORT five-component 119-23 LNP." + SORT_NOTE + " Base classic-formulation ratio "
        "unknown for 119-23 (see 119-23_classic4comp notes), so absolute SORT mol% cannot be computed "
        "either -- all composition fields left NULL.",
        dry_run,
    )
    fids["MC3_classic"] = get_or_create_formulation(
        conn, "Li2024_MC3_classic4comp", DATASET_ID, pub_id,
        lipid_ids["MC3"], lipid_ids["DSPC"], lipid_ids["DMPE-PEG2000"], lipid_ids["Cholesterol"], None,
        50.0, 10.0, 38.5, 1.5, None,
        "microfluidic mixing (benchmark, published formulation)", None, "PBS",
        "MC3 benchmark, classic four-component: MC3:DSPC:cholesterol:DMPE-PEG2000 = 50:10:38.5:1.5 "
        "mol%, printed verbatim in Methods.",
        dry_run,
    )
    fids["MC3_sort"] = get_or_create_formulation(
        conn, "Li2024_MC3_SORT", DATASET_ID, pub_id,
        lipid_ids["MC3"], lipid_ids["DSPC"], lipid_ids["DMPE-PEG2000"], lipid_ids["Cholesterol"],
        lipid_ids["DOTAP"],
        25.0, 5.0, 19.25, 0.75, 50.0,
        "microfluidic mixing, lung-targeted SORT (DOTAP added to classic 4-component mix)", None, "PBS",
        "MC3 benchmark, lung-targeted SORT: DOTAP:MC3:DSPC:cholesterol:DMPE-PEG2000 = 50:25:5:19.25:0.75 "
        "mol%, computed from the classic 50:10:38.5:1.5 base per the Methods' stated 'DOTAP to 50% of "
        "lipid phase' rule (see module docstring)." + SORT_NOTE,
        dry_run,
    )
    fids["SM102_classic"] = get_or_create_formulation(
        conn, "Li2024_SM102_classic4comp", DATASET_ID, pub_id,
        lipid_ids["SM102"], lipid_ids["DSPC"], lipid_ids["DMPE-PEG2000"], lipid_ids["Cholesterol"], None,
        50.0, 10.0, 38.5, 1.5, None,
        "microfluidic mixing (benchmark, published formulation)", None, "PBS",
        "SM102 benchmark, classic four-component: SM102:DSPC:cholesterol:DMPE-PEG2000 = 50:10:38.5:1.5 "
        "mol%, printed verbatim in Methods (grouped with MC3 in the same sentence).",
        dry_run,
    )
    fids["SM102_sort"] = get_or_create_formulation(
        conn, "Li2024_SM102_SORT", DATASET_ID, pub_id,
        lipid_ids["SM102"], lipid_ids["DSPC"], lipid_ids["DMPE-PEG2000"], lipid_ids["Cholesterol"],
        lipid_ids["DOTAP"],
        25.0, 5.0, 19.25, 0.75, 50.0,
        "microfluidic mixing, lung-targeted SORT (DOTAP added to classic 4-component mix)", None, "PBS",
        "SM102 benchmark, lung-targeted SORT: DOTAP:SM102:DSPC:cholesterol:DMPE-PEG2000 = "
        "50:25:5:19.25:0.75 mol%, computed from the classic 50:10:38.5:1.5 base per the Methods' stated "
        "'DOTAP to 50% of lipid phase' rule (see module docstring)." + SORT_NOTE,
        dry_run,
    )

    # 4. Physicochemical measurements: Supplementary Fig. 9 (6 rows, precise printed table)
    # (formulation_key, diam_mean, diam_sd, pdi_mean, pdi_sd, ee_mean, ee_sd)
    SUPPFIG9 = [
        ("119-23_classic", 95.0, 1.5, 0.12, 0.02, 85.6, None),
        ("MC3_classic", 80.0, 1.0, 0.10, 0.02, 95.6, None),
        ("SM102_classic", 80.0, 0.50, 0.14, 0.01, 94.0, None),
        ("119-23_sort", 88.0, 0.01, 0.22, 0.01, 86.4, None),
        ("MC3_sort", 114.0, 0.60, 0.15, 0.01, 80.2, None),
        ("SM102_sort", 95.0, 1.8, 0.23, 0.01, 94.2, None),
    ]
    n_phys = 0
    for key, dm, ds, pm, ps, em, es in SUPPFIG9:
        label = f"Supplementary Fig. 9, n not stated (mean+/-SD: diam {dm}+/-{ds} nm, PDI {pm}+/-{ps})"
        if insert_phys(conn, dry_run, fids[key], DATASET_ID, dm, pm, None, em, label):
            n_phys += 1

    print(f"\nLipids: 9 (119-23 + 8 Suppl. Fig. 4 tail variants) + MC3 + SM102 + DSPC + DOPE + "
          f"Cholesterol + DOTAP + DMPE-PEG2000 stub = {len(lipid_ids)}")
    print(f"Formulations: {len(fids)}")
    print(f"physicochemical_measurements rows inserted/would-insert: {n_phys}")
    print("experiments rows: 0 (none met the precise/printed-only bar in this scoped pass -- see "
          "module docstring EXCLUDED section)")

    if args.commit:
        conn.commit()
        print("\nCommitted.")
    else:
        conn.rollback()
        print("\nDry run -- no changes made. Re-run with --commit to apply.")

    conn.close()


if __name__ == "__main__":
    main()