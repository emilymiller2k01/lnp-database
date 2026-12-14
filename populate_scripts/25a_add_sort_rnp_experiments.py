#!/usr/bin/env python3
"""
17_add_sort_rnp_experiments.py

Adds the Cas9 RNP-specific data from Cheng et al. 2020 (SORT paper,
Nat Nanotechnol, doi:10.1038/s41565-020-0669-6) to the existing
'sort_paper' source_dataset. This is an ADDENDUM to 16_populate_sort_lnp.py
-- it does NOT touch or relabel any existing sort_paper rows (which are
mRNA / Cas9-mRNA+sgRNA cargo, correctly left as such).

Rationale: the SORT paper is a mixed-cargo paper. Its headline results
(Figs 1-3, most of Fig 4) are mRNA and Cas9-mRNA/sgRNA delivery. But
Fig 4f/4g report two genuine Cas9 RIBONUCLEOPROTEIN (RNP) experiments:
Cas9 protein pre-complexed with sgRNA (1:3 mole ratio), formed in PBS
(not the citrate buffer used for the mRNA formulations):
  - Fig 4f: sgTom1 RNP (reporter) -- 7% DOTAP -> liver editing,
    55% DOTAP -> lung editing (qualitative IVIS fluorescence + confocal,
    1.5 mg/kg sgRNA dose, day 7, n=3)
  - Fig 4g: sgPTEN RNP (endogenous target) -- 7% DOTAP -> liver 2.7%
    indels, 55% DOTAP -> lung 5.3% indels (T7E1 + TIDE, same dose/
    timepoint, n=3). No off-target editing detected (Supp Fig 23/24).

These use 7% and 55% DOTAP -- NOT the same as the 50% DOTAP formulation
optimized for mRNA lung delivery reported elsewhere in the paper -- so
they get their own formulation rows rather than reusing existing ones.
Base lipid ratio (5A2-SC8/DOPE/Chol/DMG-PEG) = 15/15/30/3, with DOTAP
as the variable 5th SORT component (Methods, "DOTAP mDLNP" example).

Usage:
    python 25a_add_sort_rnp_experiments.py --db /home/em3g20/lnp/lnp.db
"""

import argparse
import sqlite3
from pathlib import Path


def get_or_create_lipid_id(conn, common_name, lipid_class, smiles=None, source_dataset="sort_paper"):
    cur = conn.execute(
        "SELECT lipid_id FROM lipids WHERE LOWER(common_name) = LOWER(?) OR LOWER(lipid_code) = LOWER(?)",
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


def main():
    parser = argparse.ArgumentParser(description="Add SORT paper Cas9-RNP experiments (Fig 4f/4g) to sort_paper dataset.")
    parser.add_argument("--db", required=True, type=str)
    args = parser.parse_args()

    conn = sqlite3.connect(str(Path(args.db)))
    conn.execute("PRAGMA foreign_keys = ON")

    # publication_id should already exist from 16_populate_sort_lnp.py
    pub_row = conn.execute(
        "SELECT publication_id FROM publications WHERE doi = ?",
        ("10.1038/s41565-020-0669-6",),
    ).fetchone()
    if not pub_row:
        raise RuntimeError(
            "SORT publication row not found -- run 16_populate_sort_lnp.py first "
            "so publications/source_datasets rows for 'sort_paper' already exist."
        )
    pub_id = pub_row[0]

    lipid_5a2sc8_id = get_or_create_lipid_id(conn, "5A2-SC8", "ionizable")
    dope_id = get_or_create_lipid_id(conn, "DOPE", "helper")
    chol_id = get_or_create_lipid_id(conn, "Cholesterol", "sterol")
    dmg_peg_id = get_or_create_lipid_id(conn, "DMG-PEG2000", "peg")
    dotap_id = get_or_create_lipid_id(conn, "DOTAP", "cationic")

    # Two new formulations: 7% DOTAP and 55% DOTAP RNP-specific SORT LNPs.
    # Base ratio 5A2-SC8/DOPE/Chol/DMG-PEG = 15/15/30/3 (Methods), with
    # DOTAP added as the variable 5th component at 7% or 55% of total lipids.
    formulations = [
        {
            "formulation_id": "sort_paper_RNP_7pct_DOTAP",
            "dotap_pct": 7.0,
            "notes": "Cas9/sgRNA RNP-specific SORT LNP, 7% DOTAP (liver-tropic at this "
                     "RNP-cargo ratio -- distinct from the 50% DOTAP formulation optimized "
                     "for mRNA lung delivery elsewhere in this paper). RNP formed in 1X PBS "
                     "(not citrate buffer used for mRNA formulations); Cas9 protein:sgRNA "
                     "mole ratio fixed 1:3 (Methods).",
        },
        {
            "formulation_id": "sort_paper_RNP_55pct_DOTAP",
            "dotap_pct": 55.0,
            "notes": "Cas9/sgRNA RNP-specific SORT LNP, 55% DOTAP (lung-tropic at this "
                     "RNP-cargo ratio). RNP formed in 1X PBS; Cas9 protein:sgRNA mole ratio "
                     "fixed 1:3 (Methods).",
        },
    ]

    for f in formulations:
        conn.execute(
            """INSERT OR IGNORE INTO formulations
               (formulation_id, source_dataset, publication_id, ionizable_lipid_id,
                helper_lipid_id, sterol_lipid_id, peg_lipid_id, fifth_component_lipid_id,
                fifth_component_mol_pct, mixing_method, aqueous_buffer, notes)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (f["formulation_id"], "sort_paper", pub_id, lipid_5a2sc8_id,
             dope_id, chol_id, dmg_peg_id, dotap_id, f["dotap_pct"],
             "ethanol dilution / rapid mixing (3:1 aq:ethanol)", "1X PBS",
             f["notes"]),
        )

    # Fig 4f: sgTom1 RNP (reporter), qualitative editing readout
    experiments = [
        dict(formulation_id="sort_paper_RNP_7pct_DOTAP", cargo_type="RNP (Cas9+sgRNA)",
             target_gene="Tom1 (LoxP-stop-tdTomato reporter)", model_type="tdTom transgenic mice",
             delivery_target="liver", route_of_administration="IV (tail vein)",
             dose=1.5, dose_unit="mg/kg sgRNA", value_name="qualitative editing (IVIS fluorescence)",
             value=None,
             notes="Fig 4f. Cas9/sgTom1 RNP, 7% DOTAP SORT LNP -> liver-specific tdTom "
                   "activation, confirmed by confocal imaging of tissue sections. Day 7, n=3."),
        dict(formulation_id="sort_paper_RNP_55pct_DOTAP", cargo_type="RNP (Cas9+sgRNA)",
             target_gene="Tom1 (LoxP-stop-tdTomato reporter)", model_type="tdTom transgenic mice",
             delivery_target="lung", route_of_administration="IV (tail vein)",
             dose=1.5, dose_unit="mg/kg sgRNA", value_name="qualitative editing (IVIS fluorescence)",
             value=None,
             notes="Fig 4f. Cas9/sgTom1 RNP, 55% DOTAP SORT LNP -> lung-specific tdTom "
                   "activation, confirmed by confocal imaging of tissue sections. Day 7, n=3."),
        # Fig 4g: sgPTEN RNP (endogenous target), quantitative indel %
        dict(formulation_id="sort_paper_RNP_7pct_DOTAP", cargo_type="RNP (Cas9+sgRNA)",
             target_gene="PTEN", model_type="C57BL/6 wild-type mice",
             delivery_target="liver", route_of_administration="IV (tail vein)",
             dose=1.5, dose_unit="mg/kg sgRNA", value_name="indel % (TIDE)", value=2.7,
             notes="Fig 4g. Cas9/sgPTEN RNP, 7% DOTAP SORT LNP -> liver-specific PTEN "
                   "editing. T7E1 + TIDE quantification. No off-target editing detected "
                   "(Supp Fig 23/24). Day 7, n=3."),
        dict(formulation_id="sort_paper_RNP_55pct_DOTAP", cargo_type="RNP (Cas9+sgRNA)",
             target_gene="PTEN", model_type="C57BL/6 wild-type mice",
             delivery_target="lung", route_of_administration="IV (tail vein)",
             dose=1.5, dose_unit="mg/kg sgRNA", value_name="indel % (TIDE)", value=5.3,
             notes="Fig 4g. Cas9/sgPTEN RNP, 55% DOTAP SORT LNP -> lung-specific PTEN "
                   "editing. T7E1 + TIDE quantification. No off-target editing detected "
                   "(Supp Fig 23/24). Day 7, n=3."),
    ]

    for e in experiments:
        cols = ", ".join(e.keys())
        placeholders = ", ".join(["?"] * len(e))
        conn.execute(
            f"INSERT INTO experiments (source_dataset, publication_id, {cols}) VALUES (?, ?, {placeholders})",
            ("sort_paper", pub_id, *e.values()),
        )

    conn.commit()
    conn.close()
    print(f"Added {len(formulations)} RNP formulations and {len(experiments)} RNP experiment "
          f"rows to sort_paper dataset (Fig 4f/4g Cas9 RNP data only -- mRNA/Cas9-mRNA rows "
          f"from 16_populate_sort_lnp.py untouched).")


if __name__ == "__main__":
    main()