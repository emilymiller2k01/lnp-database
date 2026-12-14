#!/usr/bin/env python3
"""
31_load_rnp_haley_walther.py  (v3 - corrected against source PDFs)

Adds two new RNP-focused LNP source datasets to the unified database.

Datasets:
  1. haley2025_acsnano_lung_rnp
     Haley et al. 2025, ACS Nano 19, 13790-13804.
     Populated with values from the main text + Supporting Info:
       - Initial 24-ionizable-lipid screen (Supplementary Figure 1): z-avg
         size, PDI, zeta potential, RNP (Cas9) concentration for every
         lipid (C12-1..8, C14-1..8, C16-1..8) plus BASE LNP.
       - Full 25-formulation DOE library (Supplementary Table 1): exact
         DOTAP%, ionizable lipid %, DOPE%, PEG%, protein:lipid ratio for
         A1-A25 and BASE.
       - Named in-vivo-carried formulations (base, A9, A14, A24) with
         TTR/LoxP editing efficiencies from main text figures.

  2. walther2022_pharma_rnp_formulation
     Walther et al. 2022, Pharmaceutics 14(1), 213.
     Buffer x DOTAP screen; up to 80% knock-out / 20-19.2% correction
     efficiency.

CHANGES FROM v2 (this patch, after a page-by-page recheck of both main
texts and both Supporting Information files):
  - Haley Supp Fig 1.2C: C16-1 zeta potential corrected from -6.5 mV to
    +8.5 mV -- the original value had the wrong sign (pixel-position on
    the SI scatter plot places it clearly on the positive side, in line
    with the other C16 aggregating lipids).
  - Haley Supp Fig 1B: C16-8 RNP/Cas9 concentration was left as None
    (treated as missing) but a real bar exists in the source, ~37 ug/mL;
    now populated to match how every other lipid in this screen is
    handled (bar-chart estimate, noted as such).
  - Haley Supp Fig 3A: DOE formulation A12 PDI corrected from 0.375 to
    1.0 -- the SI explicitly prints A12 in the same aggregated/unstable
    PDI~1 group as A2, A3, and A11; 0.375 was actually A19's value and
    had been misattributed to A12.
  - Haley Supp Fig 3.2A: DOE formulation A6 size corrected from 180 nm
    to ~130 nm (bar-chart estimate; the original value did not match
    the printed bar and inverted the true A5<A6 size ordering).
  - Haley TTR results (Figure 6F): the paper's own text hedges these as
    "approximately 5%", "almost 10%", "nearly 20%", and "no liver indel
    formation" -- not exact figures. Notes on these four experiment rows
    now say so explicitly instead of presenting flat decimals as if they
    were precisely reported values.
  - Haley DOE physicochemical zeta potential: still left as None for all
    A1-A25/BASE. Approximate zeta data DOES exist in the SI (a color
    scale in Supp Fig 3A and an unlabeled scatter in Supp Fig 3.2C,
    roughly spanning 15-55 mV) but digitizing 26 more color-coded points
    reliably needs a proper color calibration pass, not a quick read --
    left as a documented gap rather than guessed at (see NOTE below).
  - Walther buffer x DOTAP screen: citrate (pH 4.0) and PBS (pH 7.4)
    buffers were previously recorded as two single stub formulations
    with "DOTAP not specified". Figures 2B, 2C, and 3C of the main text
    show that DOTAP 0/0.25/2/5 mol%% was in fact screened for citrate
    and PBS too, exactly as for HEPES/water. These are now recorded as
    8 separate formulations (citrate x4, PBS x4) with correct
    composition metadata. No physicochemical or efficacy values are
    populated for these 8 -- the paper does not report exact per-point
    numbers for them (only qualitative bar-chart comparisons against
    the headline HEPES/water conditions), so nothing is fabricated here.
  - Walther knock-out efficiency for HEPES+5%% DOTAP: notes now make
    clear that "80%%" is the paper's own rounded language ("as high as
    80%%" / "above 80%%") -- no decimal-precision value is printed
    anywhere in the source, so 80.0 should be read as "~80%%", not an
    exact measurement.
  - Walther viability figure for the 19.2%% correction / 15 nM dose
    escalation data point: corrected from ">90%% cell viability" to the
    paper's actual stated figure for that specific data point, "95%%
    cell viability" (the ">90%%" language in the original script was a
    separate, broader statement covering the whole dose-response range,
    not this specific point).
  - NOTE: Figure 2B/C (NHEJ knockout %% and HDR knock-in %% per A1-A25)
    are presented only as bar charts in the main text/SI with no printed
    per-bar values -- confirmed again on this pass, still not included.
  - IDEMPOTENCY FIX: previously, re-running this script after editing
    values above would either silently no-op (formulations table uses
    INSERT OR IGNORE, keyed on formulation_id) or create duplicate rows
    (physicochemical_measurements and experiments used plain INSERT with
    no de-duplication). Both load_*() functions now call
    clear_existing_dataset() first, which deletes any previously loaded
    rows for that dataset_id before re-inserting -- so running this
    script again after an edit actually replaces the old values instead
    of leaving stale duplicates or being skipped.

Usage:
    python 16_load_rnp_haley_walther.py --db /home/em3g20/lnp/lnp.db
"""

import argparse
import sqlite3
from pathlib import Path


def get_or_create_lipid_id(conn, common_name, lipid_class, smiles=None, source_dataset=None):
    cur = conn.execute(
        "SELECT lipid_id FROM lipids WHERE common_name = ? OR lipid_code = ?",
        (common_name, common_name),
    )
    row = cur.fetchone()
    if row:
        return row[0]
    placeholder_smiles = smiles or f"UNKNOWN:{common_name}"
    cur = conn.execute(
        """INSERT INTO lipids (smiles, canonical_smiles, common_name, lipid_class, source_dataset)
           VALUES (?, ?, ?, ?, ?)""",
        (placeholder_smiles, placeholder_smiles, common_name, lipid_class, source_dataset),
    )
    return cur.lastrowid


def register_dataset(conn, dataset_id, name, url, description, n_records):
    # INSERT OR REPLACE (not OR IGNORE) so that re-running the script after
    # editing a dataset's description/n_records actually refreshes them.
    conn.execute(
        """INSERT OR REPLACE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format, description, n_records)
           VALUES (?, ?, ?, ?, ?, ?, ?)""",
        (dataset_id, name, url, f"hand-transcribed:{dataset_id}", "manual-extraction", description, n_records),
    )


def get_or_create_pub(conn, doi, title, journal, year, authors, url):
    row = conn.execute("SELECT publication_id FROM publications WHERE doi = ?", (doi,)).fetchone()
    if row:
        return row[0]
    cur = conn.execute(
        """INSERT INTO publications (doi, title, journal, year, authors, url)
           VALUES (?, ?, ?, ?, ?, ?)""",
        (doi, title, journal, year, authors, url),
    )
    return cur.lastrowid


def clear_existing_dataset(conn, dataset_id):
    """Delete any previously loaded rows for this dataset_id so the script
    can be safely re-run after values above are edited -- otherwise
    formulations (INSERT OR IGNORE, keyed on formulation_id) silently keep
    their old/stale values, and physicochemical_measurements/experiments
    (plain INSERT, no dedup key) accumulate duplicate rows on every re-run.
    Children are deleted before parents to satisfy the foreign_keys=ON
    pragma set in main()."""
    conn.execute("DELETE FROM experiments WHERE source_dataset = ?", (dataset_id,))
    conn.execute("DELETE FROM physicochemical_measurements WHERE source_dataset = ?", (dataset_id,))
    conn.execute("DELETE FROM formulations WHERE source_dataset = ?", (dataset_id,))


INITIAL_SCREEN = [
    # (lipid_code, z_avg_size_nm, pdi, zeta_mV, rnp_cas9_conc_ug_mL)
    ("BASE",  None,  0.077, None,  27.5),
    ("C12-1", None,  0.109, 16.0,  29.2),
    ("C12-2", None,  0.048, 16.0,  28.5),
    ("C12-3", None,  0.055, 15.5,  42.5),
    ("C12-4", None,  0.041, 14.0,  23.5),
    ("C12-5", None,  0.072, 15.5,  25.5),
    ("C12-6", None,  0.080, 13.0,  26.0),
    ("C12-7", None,  0.055, 14.0,  28.0),
    ("C12-8", None,  0.069, 13.0,  29.0),
    ("C14-1", None,  0.069, 15.5,  29.5),
    ("C14-2", None,  0.118, 19.0,  27.0),
    ("C14-3", None,  0.059, -2.0,  36.5),
    ("C14-4", None,  0.039,  8.0,  28.0),
    ("C14-5", None,  0.090, 13.5,  27.0),
    ("C14-6", None,  0.032,  6.0,  29.0),
    ("C14-7", None,  0.265, 17.0,  29.0),
    ("C14-8", None,  0.062,  9.0,  28.5),
    ("C16-1", None,  0.013,  8.5,  33.5),   # zeta corrected: was -6.5, wrong sign (Supp Fig 1.2C)
    ("C16-2", 5224,  1.000, -5.6,  26.5),
    ("C16-3", 5707,  0.804, -5.5,   9.5),
    ("C16-4", 4382,  0.668, -6.2,  18.0),
    ("C16-5", 4781,  1.000,  1.8,  14.0),
    ("C16-6", 4382,  1.000, -15.9, 16.5),
    ("C16-7", 17785, 0.781,  2.8,  11.5),
    ("C16-8", 1979,  1.000,  7.7,  37.0),   # rnp_conc corrected: was None, real bar in Supp Fig 1B (~37 ug/mL)
]

DOE_TABLE = [
    ("A1",   "C12-200", 10, 10, 6,    0.5, 10),
    ("A2",   "C12-200", 12, 15, 8,    1,   15),
    ("A3",   "C12-200", 14, 20, 11.5, 2,   20),
    ("A4",   "C12-200", 16, 25, 15,   3,   25),
    ("A5",   "C12-200", 18, 30, 17,   3.5, 30),
    ("A6",   "C12-5",   10, 15, 11.5, 3,   30),
    ("A7",   "C12-5",   12, 20, 15,   3.5, 10),
    ("A8",   "C12-5",   14, 25, 17,   0.5, 15),
    ("A9",   "C12-5",   16, 30, 6,    1,   20),
    ("A10",  "C12-5",   18, 10, 8,    2,   25),
    ("A11",  "C14-2",   10, 20, 17,   1,   25),
    ("A12",  "C14-2",   12, 25, 6,    2,   30),
    ("A13",  "C14-2",   14, 30, 8,    3,   10),
    ("A14",  "C14-2",   16, 10, 11.5, 3.5, 15),
    ("A15",  "C14-2",   18, 15, 15,   0.5, 20),
    ("A16",  "C14-5",   10, 25, 8,    3.5, 20),
    ("A17",  "C14-5",   12, 30, 11.5, 0.5, 25),
    ("A18",  "C14-5",   14, 10, 15,   1,   30),
    ("A19",  "C14-5",   16, 15, 17,   2,   10),
    ("A20",  "C14-5",   18, 20, 6,    3,   15),
    ("A21",  "C14-7",   10, 30, 15,   2,   15),
    ("A22",  "C14-7",   12, 10, 17,   3,   20),
    ("A23",  "C14-7",   14, 15, 6,    3.5, 25),
    ("A24",  "C14-7",   16, 20, 8,    0.5, 30),
    ("A25",  "C14-7",   18, 25, 11.5, 1,   10),
    ("BASE", "C12-200", 16, 15, 15,   3,   22.5),
]

# NOTE on zeta potential: the SI encodes approximate zeta for every DOE
# formulation via a color scale in Supp Fig 3A (legend range ~15-55 mV)
# and again as an unlabeled scatter in Supp Fig 3.2C, but reliably
# digitizing 26 color-coded points needs a calibrated color-to-value pass
# rather than a quick pixel read (unlike size, which is a plain bar
# height). Left as None here rather than guessed at -- a real gap, but a
# deliberate one; a follow-up digitization pass would need to sample the
# legend's color ramp directly.
DOE_PHYSCHEM = [
    # (identifier, size_nm, pdi, zeta_mV, note)
    ("A1",  210,  0.177, None, None),
    ("A2",  1140, 1.0,   None, "PDI ~1.0 (effectively polydisperse/unstable)"),
    ("A3",  670,  1.0,   None, "PDI ~1.0 (effectively polydisperse/unstable)"),
    ("A4",  200,  0.118, None, None),
    ("A5",  150,  0.154, None, None),
    ("A6",  130,  0.153, None, None),  # size corrected: was 180, bar-chart read is ~130nm (Supp Fig 3.2A)
    ("A7",  190,  0.204, None, None),
    ("A8",  195,  0.188, None, None),
    ("A9",  195,  0.145, None, None),
    ("A10", 195,  0.157, None, None),
    ("A11", 1070, 1.0,   None, "PDI ~1.0 (effectively polydisperse/unstable)"),
    ("A12", 720,  1.0,   None, "PDI ~1.0 (effectively polydisperse/unstable)"),  # pdi corrected: was 0.375 (that was actually A19's value), SI Supp Fig 3A prints A12 in the aggregated/PDI~1 group with A2/A3/A11
    ("A13", 280,  0.171, None, None),
    ("A14", 290,  0.166, None, None),
    ("A15", 250,  0.120, None, None),
    ("A16", 105,  0.481, None, None),
    ("A17", 270,  0.277, None, None),
    ("A18", 330,  0.255, None, None),
    ("A19", 530,  0.375, None, None),
    ("A20", 205,  0.139, None, None),
    ("A21", 195,  0.106, None, None),
    ("A22", 195,  0.117, None, None),
    ("A23", 190,  0.084, None, None),
    ("A24", 205,  0.089, None, None),
    ("A25", 340,  0.186, None, None),
    ("BASE", 100, 0.088, None, None),
]


def load_haley_2025(conn):
    ds = "haley2025_acsnano_lung_rnp"
    clear_existing_dataset(conn, ds)
    register_dataset(
        conn, ds,
        "Haley et al. 2025 ACS Nano - Lung RNP LNP",
        "https://doi.org/10.1021/acsnano.4c16617",
        "24-lipid ionizable lipid screen (real z-avg/PDI/zeta/RNP conc from SI) + "
        "25-formulation DOE library (exact composition from Supp Table S1) for RNP+ssDNA "
        "LNP; in vitro EGFP knockout/BFP knock-in; in vivo DNA-barcoded biodistribution; "
        "lung-tropic formulation A14 identified, no off-target liver editing (TTR model).",
        n_records=len(INITIAL_SCREEN) + len(DOE_TABLE),
    )

    pub_id = get_or_create_pub(
        conn, "10.1021/acsnano.4c16617",
        "Lipid Nanoparticles for In Vivo Lung Delivery of CRISPR-Cas9 Ribonucleoproteins "
        "Allow Gene Editing of Clinical Targets",
        "ACS Nano", 2025,
        "Haley RM, Padilla MS, El-Mayta RD, Joseph RA, Weber JA, Figueroa-Espada CG, "
        "Mukalel AJ, Ricciardi AS, Palanki R, Geisler HC, Jester MT, Davidson BL, Mitchell MJ",
        "https://doi.org/10.1021/acsnano.4c16617",
    )

    dotap_id = get_or_create_lipid_id(conn, "DOTAP", "cationic", source_dataset=ds)
    dope_id = get_or_create_lipid_id(conn, "DOPE", "helper", source_dataset=ds)
    chol_id = get_or_create_lipid_id(conn, "Cholesterol", "sterol", source_dataset=ds)
    peg_id = get_or_create_lipid_id(conn, "Lipid-anchored PEG (Haley 2025, anchor unspecified)", "peg", source_dataset=ds)
    c12_200_id = get_or_create_lipid_id(conn, "C12-200", "ionizable", source_dataset=ds)

    screen_formulation_ids = {}
    for lipid_code, z_avg, pdi, zeta, rnp_conc in INITIAL_SCREEN:
        if lipid_code == "BASE":
            lid = c12_200_id
            fid = "haley2025_screen_BASE"
        else:
            lid = get_or_create_lipid_id(conn, lipid_code, "ionizable", source_dataset=ds)
            fid = f"haley2025_screen_{lipid_code}"
        screen_formulation_ids[lipid_code] = fid

        conn.execute(
            """INSERT OR IGNORE INTO formulations
               (formulation_id, source_dataset, publication_id, ionizable_lipid_id,
                helper_lipid_id, sterol_lipid_id, peg_lipid_id, fifth_component_lipid_id,
                mixing_method, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (fid, ds, pub_id, lid, dope_id, chol_id, peg_id, dotap_id,
             "microfluidic (staggered herringbone, in-house device)",
             f"Initial 24-lipid ionizable screen (Supp Fig 1), lipid identifier {lipid_code}. "
             f"5-component LNP: ionizable lipid + DOTAP + DOPE + cholesterol + lipid-PEG."),
        )
        conn.execute(
            """INSERT INTO physicochemical_measurements
               (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv, batch_or_replicate_label)
               VALUES (?, ?, ?, ?, ?, ?)""",
            (fid, ds, z_avg, pdi, zeta, "Initial ionizable lipid screen (Supp Fig 1A/1.2C), n=3"),
        )
        if rnp_conc is not None:
            conn.execute(
                """INSERT INTO experiments
                   (formulation_id, source_dataset, publication_id, cargo_type,
                    model_type, delivery_target, value_name, value, unnormalized_value, notes)
                   VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                (fid, ds, pub_id, "RNP (protein + sgRNA)", "N/A (LNP characterization, not cell assay)",
                 "in_vitro", "Cas9 protein concentration (ug/mL, micro-BCA assay)", rnp_conc, rnp_conc,
                 "RNP/Cas9 loading in LNP, bar-chart estimate from Supp Fig 1B."),
            )

    top_performers = ["C12-5", "C14-2", "C14-5", "C14-7"]
    for lipid_code in top_performers:
        fid = screen_formulation_ids[lipid_code]
        conn.execute(
            """INSERT INTO experiments
               (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                model_type, delivery_target, value_name, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (fid, ds, pub_id, "RNP (protein + sgRNA)", "EGFP", "H1299", "in_vitro",
             "%EGFP+ cells reduced (qualitative: comparable to base LNP)",
             "Top performer among 24 ionizable lipids; efficacy similar to base LNP, "
             "significantly better than CRISPRmax control (Figure 1C,D)."),
        )

    doe_formulation_ids = {}
    for identifier, ion_lipid_name, dotap_pct, ion_pct, dope_pct, peg_pct, ptl_denom in DOE_TABLE:
        lid = c12_200_id if ion_lipid_name == "C12-200" else get_or_create_lipid_id(
            conn, ion_lipid_name, "ionizable", source_dataset=ds
        )
        fid = f"haley2025_DOE_{identifier}"
        doe_formulation_ids[identifier] = fid
        conn.execute(
            """INSERT OR IGNORE INTO formulations
               (formulation_id, source_dataset, publication_id, ionizable_lipid_id,
                helper_lipid_id, sterol_lipid_id, peg_lipid_id, fifth_component_lipid_id,
                ionizable_mol_pct, peg_mol_pct, fifth_component_mol_pct,
                cationic_lipid_to_cargo_wt_ratio, mixing_method, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (fid, ds, pub_id, lid, dope_id, chol_id, peg_id, dotap_id,
             ion_pct, peg_pct, dotap_pct, ptl_denom,
             "microfluidic (staggered herringbone, in-house device)",
             f"DOE library formulation {identifier} (Supp Table S1). Ionizable lipid: "
             f"{ion_lipid_name}, DOPE {dope_pct} mol%%, DOTAP {dotap_pct} mol%%, "
             f"PEG {peg_pct} mol%%, ionizable {ion_pct} mol%%, protein:lipid weight ratio "
             f"1:{ptl_denom}. Cholesterol held fixed at molar ratio 30 (not a percent in "
             f"this table's units)."),
        )
        conn.execute(
            "UPDATE formulations SET helper_mol_pct = ? WHERE formulation_id = ?",
            (dope_pct, fid),
        )

    for identifier, size_nm, pdi, zeta_mv, note in DOE_PHYSCHEM:
        fid = doe_formulation_ids[identifier]
        conn.execute(
            """INSERT INTO physicochemical_measurements
               (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv, batch_or_replicate_label)
               VALUES (?, ?, ?, ?, ?, ?)""",
            (fid, ds, size_nm, pdi, zeta_mv,
             note or "DOE library characterization (Supp Fig 3A/3.2A), n=3, size is a "
                     "bar-chart estimate (no exact nm printed); PDI is a printed value."),
        )

    named_map = {"haley2025_base_LNP": "BASE", "haley2025_A9": "A9",
                 "haley2025_A14": "A14", "haley2025_A24": "A24"}
    for alias, doe_id in named_map.items():
        fid = doe_formulation_ids[doe_id]
        conn.execute(
            "UPDATE formulations SET notes = notes || ? WHERE formulation_id = ?",
            (f" [Also referred to as '{alias}' in main text -- one of 4 formulations "
             f"carried forward to in vivo counter-screening and TTR/LoxP editing studies.]",
             fid),
        )

    ttr_results = [
        ("BASE", 5.0, "lung", "indel %", "Paper text states 'approximately 5%' (p. 13798, Figure 6F); not an exact printed value."),
        ("BASE", 10.0, "liver", "indel %", "Paper text states 'almost 10%' (p. 13798, Figure 6F) -- graphed bar mean reads closer to ~8%; treat 10.0 as an upper-bound rounding, not an exact measurement."),
        ("A14", 20.0, "lung", "indel %", "Paper text states 'nearly 20%' (p. 13798, Figure 6F); not an exact printed value."),
        ("A14", 0.0, "liver", "indel % (no liver indels observed)", "Paper text states 'no liver indel formation' (p. 13798, Figure 6F)."),
    ]
    for doe_id, value, target, value_name, precision_note in ttr_results:
        fid = doe_formulation_ids[doe_id]
        conn.execute(
            """INSERT INTO experiments
               (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                model_type, delivery_target, route_of_administration, dose, dose_unit,
                value_name, value, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (fid, ds, pub_id, "RNP (protein + sgRNA)", "TTR", "C57BL/6J mice", target,
             "IV (tail vein)", 0.15, "mg sgRNA/kg", value_name, value,
             "TTR editing model; clinically relevant target for transthyretin amyloidosis "
             f"(Figure 6F). {precision_note}"),
        )

    loxp_results = [
        ("A14", "singlets", 8.0),
        ("A14", "endothelial cells (CD31+)", 16.0),
        ("A14", "epithelial cells (CD326+)", 6.0),
    ]
    for doe_id, target, pct in loxp_results:
        fid = doe_formulation_ids[doe_id]
        conn.execute(
            """INSERT INTO experiments
               (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                model_type, delivery_target, route_of_administration, dose, dose_unit,
                value_name, value, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (fid, ds, pub_id, "RNP (protein + sgRNA)", "LoxP-stop cassette (Ai14/Ai6)",
             "Ai14/Ai6 crossed mice", "lung", "IV (tail vein)", 0.15, "mg sgRNA/kg",
             "editing efficiency (%, tdTomato/zsGreen+)", pct,
             "Dose-responsive editing; up to 3 daily injections (Figure 6C,D). Paper text "
             "states 'nearly 8%/16%/6%' respectively; underlying panel shows ~7.92/16.51/6.26%."),
        )

    print(f"  [{ds}] loaded {len(INITIAL_SCREEN) + len(DOE_TABLE)} formulations "
          f"({len(INITIAL_SCREEN)} initial screen + {len(DOE_TABLE)} DOE library), "
          f"{len(INITIAL_SCREEN) + len(top_performers) + len(ttr_results) + len(loxp_results)} experiment rows, "
          f"{len(INITIAL_SCREEN) + len(DOE_PHYSCHEM)} physicochemical rows")


def load_walther_2022(conn):
    ds = "walther2022_pharma_rnp_formulation"
    clear_existing_dataset(conn, ds)

    pub_id = get_or_create_pub(
        conn, "10.3390/pharmaceutics14010213",
        "Impact of Formulation Conditions on Lipid Nanoparticle Characteristics and "
        "Functional Delivery of CRISPR RNP for Gene Knock-Out and Correction",
        "Pharmaceutics", 2022,
        "Walther J, Wilbie D, Tissingh VSJ, Oktem M, van der Veen H, Lou B, Mastrobattista E",
        "https://doi.org/10.3390/pharmaceutics14010213",
    )

    c12_200_id = get_or_create_lipid_id(conn, "C12-200", "ionizable", source_dataset=ds)
    dope_id = get_or_create_lipid_id(conn, "DOPE", "helper", source_dataset=ds)
    chol_id = get_or_create_lipid_id(conn, "Cholesterol", "sterol", source_dataset=ds)
    peg_dmg_id = get_or_create_lipid_id(conn, "PEG-DMG", "peg", source_dataset=ds)
    dotap_id = get_or_create_lipid_id(conn, "DOTAP", "cationic", source_dataset=ds)

    # Citrate and PBS buffers were previously recorded as two vague
    # "DOTAP not specified" stub formulations. Figures 2B, 2C, and 3C show
    # DOTAP 0/0.25/2/5 mol%% was screened for citrate and PBS as well, same
    # as HEPES/water -- corrected to 8 explicit formulations below. No
    # physicochemical/efficacy values are attached to these 8 because the
    # paper reports only qualitative bar-chart comparisons for them, not
    # exact per-point numbers (unlike the headline HEPES/water conditions).
    conditions = [
        ("walther2022_LNP-RNP_citrate_0dotap",    "100 mM citrate buffer pH 4.0", 0.0,  False, None),
        ("walther2022_LNP-RNP_citrate_0.25dotap", "100 mM citrate buffer pH 4.0", 0.25, False, None),
        ("walther2022_LNP-RNP_citrate_2dotap",    "100 mM citrate buffer pH 4.0", 2.0,  False, None),
        ("walther2022_LNP-RNP_citrate_5dotap",    "100 mM citrate buffer pH 4.0", 5.0,  False, None),
        ("walther2022_LNP-RNP_PBS_0dotap",        "Dulbecco's PBS pH 7.4",        0.0,  False, None),
        ("walther2022_LNP-RNP_PBS_0.25dotap",     "Dulbecco's PBS pH 7.4",        0.25, False, None),
        ("walther2022_LNP-RNP_PBS_2dotap",        "Dulbecco's PBS pH 7.4",        2.0,  False, None),
        ("walther2022_LNP-RNP_PBS_5dotap",        "Dulbecco's PBS pH 7.4",        5.0,  False, None),
        ("walther2022_LNP-RNP_HEPES_0dotap",      "50 mM HEPES pH 7.4",           0.0,  False, None),
        ("walther2022_LNP-RNP_HEPES_5dotap",      "50 mM HEPES pH 7.4",           5.0,  False, None),
        ("walther2022_LNP-RNP_water_0dotap",      "nuclease-free water",          0.0,  False, None),
        ("walther2022_LNP-RNP_water_2dotap",      "nuclease-free water",          2.0,  False, None),
        ("walther2022_LNP-RNP_water_5dotap",      "nuclease-free water",          5.0,  False, None),
        ("walther2022_LNP-RNP-HDR_water_0.25dotap_1-2", "nuclease-free water", 0.25, True, "1:2"),
        ("walther2022_LNP-RNP-HDR_HEPES_0.25dotap_1-2", "50 mM HEPES pH 7.4",  0.25, True, "1:2"),
    ]

    register_dataset(
        conn, ds,
        "Walther et al. 2022 Pharmaceutics - RNP formulation conditions",
        "https://doi.org/10.3390/pharmaceutics14010213",
        "C12-200-based LNP-RNP (knock-out) and LNP-RNP-HDR (correction) formulations; "
        "buffer composition x DOTAP mol%% screen across citrate/PBS/HEPES/water; "
        "HEK293T stoplight (NHEJ) and EGFP->BFP (HDR) reporter assays; up to ~80%% "
        "knock-out (paper's own rounded figure, no decimal precision reported), ~19-20%% "
        "correction.",
        n_records=len(conditions),
    )

    for fid, buffer, dotap_pct, has_hdr, hdr_ratio in conditions:
        notes = f"Complexation buffer: {buffer}."
        if has_hdr:
            notes += f" LNP-RNP-HDR, RNP:HDR-template molar ratio {hdr_ratio}."
        if buffer in ("100 mM citrate buffer pH 4.0", "Dulbecco's PBS pH 7.4"):
            notes += (" No exact physicochemical/efficacy values reported in the source for "
                      "this specific buffer x DOTAP%% combination -- only qualitative "
                      "comparison bars in Figs 2B/2C/3C against the HEPES/water conditions.")
        conn.execute(
            """INSERT OR IGNORE INTO formulations
               (formulation_id, source_dataset, publication_id, ionizable_lipid_id,
                helper_lipid_id, sterol_lipid_id, peg_lipid_id, fifth_component_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                fifth_component_mol_pct, mixing_method, aqueous_buffer, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (fid, ds, pub_id, c12_200_id, dope_id, chol_id, peg_dmg_id, dotap_id,
             35.0, 16.0, 46.5, 2.5, dotap_pct,
             "pipette mixing, 3:1 vol ratio RNP:lipids, 40:1 w/w total lipid:sgRNA",
             buffer, notes),
        )

    phys_rows = [
        ("walther2022_LNP-RNP_water_5dotap", 1000.0, 0.8, None,
         "Colloidally unstable / aggregated (water + DOTAP 5 mol%%)."),
        ("walther2022_LNP-RNP_water_2dotap", None, None, None,
         "Elevated PDI noted for water + DOTAP 2 mol%% (exact value not given in main text)."),
    ]
    for fid, size, pdi, zeta, note in phys_rows:
        conn.execute(
            """INSERT INTO physicochemical_measurements
               (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv, batch_or_replicate_label)
               VALUES (?, ?, ?, ?, ?, ?)""",
            (fid, ds, size, pdi, zeta, note),
        )
    conn.execute(
        """INSERT INTO physicochemical_measurements
           (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv, batch_or_replicate_label)
           VALUES (?, ?, ?, ?, ?, ?)""",
        ("walther2022_LNP-RNP_HEPES_5dotap", ds, 150.0, 0.15, -12.5,
         "Representative midpoint of reported general range (100-200nm, PDI<0.2, zeta -5 to "
         "-20mV); not an exact reported value -- see Fig 2B/C for precise per-condition data."),
    )

    experiments = [
        ("walther2022_LNP-RNP_HEPES_5dotap", "RNP", "reporter (mCherry->EGFP stoplight)",
         "HEK293T stoplight", "in_vitro", "gene knock-out efficiency (%)", 80.0,
         "Best-performing LNP-RNP: HEPES buffer, DOTAP 5 mol%%. EC50 = 0.2 nM. Paper's own "
         "language is 'as high as 80%%' / 'above 80%%' (Abstract; Conclusion iii) -- no "
         "decimal-precision value is printed anywhere in the source; treat 80.0 as ~80%%."),
        ("walther2022_LNP-RNP_HEPES_0dotap", "RNP", "reporter (mCherry->EGFP stoplight)",
         "HEK293T stoplight", "in_vitro", "EC50 (nM)", 0.8,
         "DOTAP 0 mol%% formulation, HEPES buffer."),
        ("walther2022_LNP-RNP-HDR_water_0.25dotap_1-2", "RNP (protein + sgRNA)",
         "reporter (EGFP->BFP)", "HEK293T-EGFP", "in_vitro", "gene correction efficiency (%)", 11.4,
         "Screening result at RNP conc 7.7 nM; knock-out efficacy 59.6%% same formulation."),
        ("walther2022_LNP-RNP-HDR_water_0.25dotap_1-2", "RNP (protein + sgRNA)",
         "reporter (EGFP->BFP)", "HEK293T-EGFP", "in_vitro", "gene correction efficiency, dose-escalated (%)", 19.2,
         "Dose-escalation result at 15 nM RNP, 95%% cell viability (paper's exact figure for "
         "this data point). EC50 (correction) = 7 nM, EC50 (knock-out) = 1 nM."),
        ("walther2022_LNP-RNP-HDR_HEPES_0.25dotap_1-2", "RNP (protein + sgRNA)",
         "reporter (EGFP->BFP)", "HEK293T-EGFP", "in_vitro", "EC50 gene correction (nM)", 47.0,
         "HEPES-buffered LNP-RNP-HDR; EC50 knock-out = 10 nM (same formulation)."),
    ]
    for fid, cargo, target_gene, model, target, value_name, value, notes in experiments:
        conn.execute(
            """INSERT INTO experiments
               (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                model_type, delivery_target, value_name, value, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (fid, ds, pub_id, cargo, target_gene, model, target, value_name, value, notes),
        )

    print(f"  [{ds}] loaded {len(conditions)} formulations, {len(experiments)} experiment rows, "
          f"{len(phys_rows) + 1} physicochemical rows")


def main():
    parser = argparse.ArgumentParser(description="Load Haley 2025 and Walther 2022 RNP-LNP data.")
    parser.add_argument("--db", required=True, type=str)
    args = parser.parse_args()

    db_path = Path(args.db)
    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA foreign_keys = ON")

    print("Loading Haley et al. 2025 (ACS Nano, lung RNP LNP)...")
    load_haley_2025(conn)

    print("Loading Walther et al. 2022 (Pharmaceutics, RNP formulation conditions)...")
    load_walther_2022(conn)

    conn.commit()
    conn.close()
    print("\nDone. Run explore_lnp.py again to confirm the RNP counts increased / values updated.")


if __name__ == "__main__":
    main()