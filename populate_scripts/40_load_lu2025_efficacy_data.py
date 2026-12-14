#!/usr/bin/env python3
"""
load_lu2025_efficacy_data.py

ADDS to the already-loaded Lu et al. 2025 Sci Adv dataset (dataset_id
lu2025_spleen_tropic_lnp, DOI 10.1126/sciadv.ady5579) -- does NOT create a
new source_dataset/publication/formulations, and does NOT re-load anything
already present (Tables S1-S4's lipid composition + physicochemical data
for the top-15 RNP and top-15 Cre formulations, verified byte-for-byte
against the DB earlier this session).

WHAT THIS ADDS (all exact, printed values -- nothing chart-estimated):
  1. Biodistribution by organ at 6/24/48 h for the two lead formulations,
     F48 (RNP) and F53 (Cre) -- Fig. 7, A and E (printed pie-chart labels).
  2. Immune-cell-population uptake distribution at 6/24/48 h for F48 and
     F53 -- Fig. 7, B and F (printed pie-chart labels).
  3. Edited-cell-type composition for F48 (spleen, day 7) and F53 (spleen)
     -- Fig. 3C and Fig. 6F (printed pie-chart labels).
  4. CCR5 knockout: % reduction in CCR5+ CD4+ T cells at day 5/10 (flow)
     and % reduction in CCR5 protein at day 10/15 (Western) -- Results
     text, printed numbers.
  5. PD-1 knockout: % reduction in PD-1+ CD45+CD3+ and CD3+CD8+ T cells
     (flow, day 10) and % reduction in PD-1 protein (Western, day 10) --
     Results text, printed numbers.
  6. B16-OVA tumor model: % reduction in PD-1 expression on CD3+ and
     CD3+CD8+ tumor-infiltrating lymphocytes at day 18 (with SEM, folded
     into notes since physicochemical_measurements/experiments has no
     dedicated SEM column) -- Results text, printed numbers.
  7. Cargo-swap experiment (Discussion text): F53 (the Cre-optimized
     formulation) loaded with RNP instead -> EE ~52%; F48 (the
     RNP-optimized formulation) loaded with Cre instead -> ~6.3 um,
     polydisperse. Added to physicochemical_measurements against the SAME
     formulation_ids, disambiguated via batch_or_replicate_label -- the
     exact pattern already used in this dataset to distinguish
     Lu2025_F47_18PG's RNP-screen vs Cre-screen measurements.

DELIBERATELY EXCLUDED (chart-only, no printed numbers -- consistent with
this session's rule against guessing exact values off a bar/box plot):
  - Fig. 2B / Fig. 6B: individual formulation in-vitro %tdTom+ for the
    "top 45"/"top 50" beyond the already-loaded top-15 (Table S2/S4
    already covers those 15 with exact numbers).
  - Fig. 3D: organ/cell-type gene-editing % (liver, lung breakdowns).
  - fig. S6: cluster-level organ tdTom% (also POOLED across 5
    formulations per cluster -- no single formulation_id to attach it to).
  - fig. S7: DOTAP-I / 18PG-I CLUSTER cell-type composition -- has exact
    printed numbers, but is pooled across 5 formulations per cluster, so
    there's no single formulation_id to key it to. Skipped for that
    structural reason, not a precision reason -- ask if you want a
    cluster-level table added separately instead.
  - fig. S8 endocytosis-inhibitor uptake, fig. S14 CCR5/PD-1 box plots,
    fig. S17 viability -- bar/box charts, no printed values.

NOTE ON A PAPER-TEXT DISCREPANCY: the Discussion text names the Cre lead
formulation "F52", but Table S4's top row (matching the exact stated zeta
potential -0.73 mV and EE 95.6%) is formulation 53, i.e. the already-loaded
Lu2025_F53_18PG. Treated as a typo in the paper and resolved using the
table value (which also matches the formulation_id already in the DB),
not the prose. Flagging this here in case it matters for how you cite it.

Requires the lu2025_spleen_tropic_lnp source_dataset, its publication row
(doi=10.1126/sciadv.ady5579), and formulation_ids Lu2025_F48_18PG /
Lu2025_F53_18PG to already exist -- this script looks them up rather than
assuming an id, and aborts with a clear error if any are missing instead
of silently creating a duplicate.

Idempotent: every experiments insert is deduped on
(formulation_id, value_name, replicate_label, delivery_target) and every
physicochemical_measurements insert on
(formulation_id, batch_or_replicate_label) -- safe to re-run.

Usage:
    python 40_load_lu2025_efficacy_data.py /scratch/em3g20/lnp_data/lnp.db
    python 40_load_lu2025_efficacy_data.py /scratch/em3g20/lnp_data/lnp.db --dry-run
"""

import argparse
import sqlite3

DATASET_ID = "lu2025_spleen_tropic_lnp"
DOI = "10.1126/sciadv.ady5579"
F48 = "Lu2025_F48_18PG"   # RNP lead formulation
F53 = "Lu2025_F53_18PG"   # Cre lead formulation (paper's prose says "F52" -- see note above)

ROUTE = "iv"
DOSE = 50.0
DOSE_UNIT = "ug cargo protein/mouse"


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def require(conn, sql, params, what):
    row = conn.execute(sql, params).fetchone()
    if row is None:
        raise SystemExit(f"ERROR: expected {what} not found in the database -- "
                          f"aborting rather than creating a duplicate. ({sql} {params})")
    return row[0]


def experiment_exists(conn, formulation_id, value_name, replicate_label, delivery_target):
    row = conn.execute(
        "SELECT 1 FROM experiments WHERE formulation_id = ? AND value_name = ? "
        "AND replicate_label IS ? AND delivery_target IS ? LIMIT 1",
        (formulation_id, value_name, replicate_label, delivery_target),
    ).fetchone()
    return row is not None


def phys_exists(conn, formulation_id, batch_label):
    row = conn.execute(
        "SELECT 1 FROM physicochemical_measurements WHERE formulation_id = ? "
        "AND batch_or_replicate_label = ? LIMIT 1",
        (formulation_id, batch_label),
    ).fetchone()
    return row is not None


def main():
    p = argparse.ArgumentParser()
    p.add_argument("db_path")
    p.add_argument("--dry-run", action="store_true", help="preview only, no writes")
    args = p.parse_args()

    conn = sqlite3.connect(args.db_path)

    section("Verifying prerequisites")
    publication_id = require(
        conn, "SELECT publication_id FROM publications WHERE doi = ?", (DOI,), "publications row"
    )
    require(
        conn, "SELECT 1 FROM source_datasets WHERE dataset_id = ?", (DATASET_ID,), "source_datasets row"
    )
    for fid in (F48, F53):
        require(conn, "SELECT 1 FROM formulations WHERE formulation_id = ?", (fid,), f"formulation {fid}")
    print(f"  publication_id={publication_id}, source_dataset={DATASET_ID}, "
          f"formulations {F48} and {F53} all confirmed present.")

    # ------------------------------------------------------------------
    # Build the experiments rows
    # ------------------------------------------------------------------
    rows = []  # each: dict of experiments columns

    def add_exp(formulation_id, value_name, value, replicate_label, delivery_target,
                model_type, cargo_type, target_gene, notes):
        rows.append(dict(
            formulation_id=formulation_id, source_dataset=DATASET_ID, publication_id=publication_id,
            cargo_type=cargo_type, target_gene=target_gene, model_type=model_type,
            delivery_target=delivery_target, route_of_administration=ROUTE,
            dose=DOSE, dose_unit=DOSE_UNIT, value_name=value_name, value=value,
            unnormalized_value=None, batch_or_individual_or_barcoded=None,
            experimenter_id=None, replicate_label=replicate_label, notes=notes,
        ))

    # -- 1. Biodistribution by organ, F48 (RNP), Fig. 7A --------------------
    biodist_f48 = {
        "6h": {"Liver": 57.00, "Kidney": 13.00, "Spleen": 8.00, "Lung": 14.00, "Heart": 8.00},
        "24h": {"Liver": 60.34, "Kidney": 15.52, "Spleen": 6.06, "Lung": 10.34, "Heart": 6.90},
        "48h": {"Liver": 61.68, "Kidney": 14.02, "Spleen": 7.48, "Lung": 10.28, "Heart": 6.54},
    }
    for tp, organs in biodist_f48.items():
        for organ, pct in organs.items():
            add_exp(F48, "biodistribution_pct_radiant_efficiency", pct, f"timepoint={tp}", organ,
                    "C57BL/6 mice, IVIS (Cy5-labeled DMG-PEG on RNP LNP)", "RNP", None,
                    "Fig. 7A -- printed pie-chart label, not chart-estimated.")

    # -- 2. Biodistribution by organ, F53 (Cre), Fig. 7E ---------------------
    biodist_f53 = {
        "6h": {"Liver": 76.00, "Kidney": 15.03, "Spleen": 2.28, "Lung": 4.89, "Heart": 0.90},
        "24h": {"Liver": 74.75, "Kidney": 13.13, "Spleen": 4.04, "Lung": 6.06, "Heart": 2.02},
        "48h": {"Liver": 79.00, "Kidney": 10.00, "Spleen": 4.00, "Lung": 5.00, "Heart": 2.00},
    }
    for tp, organs in biodist_f53.items():
        for organ, pct in organs.items():
            add_exp(F53, "biodistribution_pct_radiant_efficiency", pct, f"timepoint={tp}", organ,
                    "C57BL/6 mice, IVIS (Cy5-labeled DMG-PEG on Cre LNP)", "Cre recombinase protein", None,
                    "Fig. 7E -- printed pie-chart label, not chart-estimated.")

    # -- 3. Immune-cell uptake distribution, F48 (RNP), Fig. 7B --------------
    uptake_f48 = {
        "6h": {"T cell": 52.00, "B cell": 17.00, "Myeloid-like": 6.00, "Dendritic-like": 25.00},
        "24h": {"T cell": 34.00, "B cell": 12.00, "Myeloid-like": 9.00, "Dendritic-like": 45.00},
        "48h": {"T cell": 29.00, "B cell": 11.00, "Myeloid-like": 10.00, "Dendritic-like": 50.00},
    }
    for tp, cells in uptake_f48.items():
        for cell, pct in cells.items():
            add_exp(F48, "pct_of_Cy5pos_cells_in_spleen_immune_population", pct, f"timepoint={tp}", cell,
                    "C57BL/6 mice, spleen flow cytometry (Cy5+ gating)", "RNP", None,
                    "Fig. 7B -- printed pie-chart label, not chart-estimated.")

    # -- 4. Immune-cell uptake distribution, F53 (Cre), Fig. 7F --------------
    uptake_f53 = {
        "6h": {"T cell": 18.00, "B cell": 21.27, "Myeloid-like": 8.45, "Dendritic-like": 52.28},
        "24h": {"T cell": 17.40, "B cell": 24.22, "Myeloid-like": 9.93, "Dendritic-like": 48.55},
        "48h": {"T cell": 11.93, "B cell": 11.51, "Myeloid-like": 3.66, "Dendritic-like": 72.90},
    }
    for tp, cells in uptake_f53.items():
        for cell, pct in cells.items():
            add_exp(F53, "pct_of_Cy5pos_cells_in_spleen_immune_population", pct, f"timepoint={tp}", cell,
                    "C57BL/6 mice, spleen flow cytometry (Cy5+ gating)", "Cre recombinase protein", None,
                    "Fig. 7F -- printed pie-chart label, not chart-estimated.")

    # -- 5. Edited (tdTom+) cell-type composition, F48, Fig. 3C --------------
    edited_f48 = {"T cell": 67.0, "B cell": 10.0, "Myeloid-like": 13.0, "Dendritic-like": 10.0}
    for cell, pct in edited_f48.items():
        add_exp(F48, "pct_of_tdTomPos_edited_cells_by_type", pct, "day=7", cell,
                "Ai9 mice, spleen, day 7 post-injection", "RNP", "Ai9 (Rosa26-CAG-LSL-tdTomato)",
                "Fig. 3C -- printed pie-chart label, not chart-estimated.")

    # -- 6. Edited (tdTom+) cell-type composition, F53, Fig. 6F --------------
    edited_f53 = {"Dendritic-like": 44.16, "B cell": 28.66, "T cell": 15.38, "Myeloid-like": 11.80}
    for cell, pct in edited_f53.items():
        add_exp(F53, "pct_of_tdTomPos_edited_cells_by_type", pct, "day=NA", cell,
                "Ai9 mice, spleen (cluster-mode in vivo screening)", "Cre recombinase protein",
                "Ai9 (Rosa26-CAG-LSL-tdTomato)",
                "Fig. 6F -- printed pie-chart label, not chart-estimated. Exact day not stated "
                "in the figure legend (compare Fig. 3C's F48 data, stated as day 7).")

    # -- 7. CCR5 knockout, F48, Results text ----------------------------------
    add_exp(F48, "pct_reduction_CCR5pos_CD4Tcells_flow", 45.0, "day=5", "CD4+ T cells (blood)",
            "C57BL/6 mice, flow cytometry vs. PBS control", "RNP", "CCR5",
            "Results text: \"45 and 40% reduction in CCR5 expression in CD4+ T cells on day 5 and 10\".")
    add_exp(F48, "pct_reduction_CCR5pos_CD4Tcells_flow", 40.0, "day=10", "CD4+ T cells (blood)",
            "C57BL/6 mice, flow cytometry vs. PBS control", "RNP", "CCR5",
            "Results text: \"45 and 40% reduction in CCR5 expression in CD4+ T cells on day 5 and 10\".")
    add_exp(F48, "pct_reduction_CCR5_protein_western", 54.0, "day=10", "CD4+ T cells (blood)",
            "C57BL/6 mice, Western blot vs. PBS control", "RNP", "CCR5",
            "Results text: \"CCR5 protein levels decreased by 54 and 49% ... on day 10 and 15\".")
    add_exp(F48, "pct_reduction_CCR5_protein_western", 49.0, "day=15", "CD4+ T cells (spleen)",
            "C57BL/6 mice, Western blot vs. PBS control", "RNP", "CCR5",
            "Results text: \"CCR5 protein levels decreased by 54 and 49% ... on day 10 and 15\".")

    # -- 8. PD-1 knockout, F48, Results text -----------------------------------
    add_exp(F48, "pct_reduction_PD1pos_Tcells_flow", 70.0, "day=10", "CD45+CD3+ T cells (spleen)",
            "C57BL/6 mice, flow cytometry vs. PBS control", "RNP", "PD-1 (Pdcd1)",
            "Results text: \"70% reduction in PD-1 expression in CD45+CD3+ T cells\".")
    add_exp(F48, "pct_reduction_PD1pos_Tcells_flow", 85.0, "day=10", "CD3+CD8+ T cells (spleen)",
            "C57BL/6 mice, flow cytometry vs. PBS control", "RNP", "PD-1 (Pdcd1)",
            "Results text: \"85% reduction in PD-1 expression ... in CD3+CD8+ cytotoxic T cells\".")
    add_exp(F48, "pct_reduction_PD1_protein_western", 60.0, "day=10", "spleen lymphocytes",
            "C57BL/6 mice, Western blot vs. PBS control", "RNP", "PD-1 (Pdcd1)",
            "Results text: \"PD-1 protein levels decreased by 60% following F48 LNP treatment on day 10\".")

    # -- 9. B16-OVA tumor model, PD-1 knockout in TILs, Results text ----------
    add_exp(F48, "pct_reduction_PD1_TIL_flow", 27.5, "day=18", "CD3+ tumor-infiltrating lymphocytes",
            "C57BL/6 mice, B16-OVA melanoma model, flow cytometry vs. mOVA-LNP-only control", "RNP",
            "PD-1 (Pdcd1)",
            "Results text: \"27.5 +/- 9.0% ... reduction in PD-1 expression on CD3+ ... T cells\" "
            "(SEM given in text; no SEM column in this schema, folded into notes here).")
    add_exp(F48, "pct_reduction_PD1_TIL_flow", 35.3, "day=18", "CD3+CD8+ tumor-infiltrating lymphocytes",
            "C57BL/6 mice, B16-OVA melanoma model, flow cytometry vs. mOVA-LNP-only control", "RNP",
            "PD-1 (Pdcd1)",
            "Results text: \"35.3 +/- 11.5% reduction ... in CD3+CD8+ T cells\" "
            "(SEM given in text; no SEM column in this schema, folded into notes here).")

    # ------------------------------------------------------------------
    # Insert experiments (deduped)
    # ------------------------------------------------------------------
    section("experiments rows")
    n_inserted, n_skipped = 0, 0
    for r in rows:
        if experiment_exists(conn, r["formulation_id"], r["value_name"], r["replicate_label"], r["delivery_target"]):
            n_skipped += 1
            continue
        n_inserted += 1
        if not args.dry_run:
            conn.execute(
                """INSERT INTO experiments
                   (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                    model_type, delivery_target, route_of_administration, dose, dose_unit,
                    value_name, value, unnormalized_value, batch_or_individual_or_barcoded,
                    experimenter_id, replicate_label, notes)
                   VALUES (:formulation_id, :source_dataset, :publication_id, :cargo_type, :target_gene,
                           :model_type, :delivery_target, :route_of_administration, :dose, :dose_unit,
                           :value_name, :value, :unnormalized_value, :batch_or_individual_or_barcoded,
                           :experimenter_id, :replicate_label, :notes)""",
                r,
            )
    print(f"  {n_inserted} new rows {'would be ' if args.dry_run else ''}inserted, "
          f"{n_skipped} already present (skipped).")

    # ------------------------------------------------------------------
    # 10. Cargo-swap experiment -> physicochemical_measurements
    # ------------------------------------------------------------------
    section("physicochemical_measurements rows (cargo-swap experiment)")
    phys_rows = [
        dict(formulation_id=F53, source_dataset=DATASET_ID, size_nm=None, pdi=None,
             zeta_potential_mv=None, encapsulation_efficiency_pct=52.0, loading_capacity=None,
             total_flow_rate=None, flow_rate_ratio=None, chip_type=None, aqueous_phase=None,
             is_synthetic=0,
             batch_or_replicate_label="cargo-swap: RNP loaded into the Cre-optimized F53 formulation "
                                       "(Discussion text, approximate value \"~52%\")"),
        dict(formulation_id=F48, source_dataset=DATASET_ID, size_nm=6300.0, pdi=None,
             zeta_potential_mv=None, encapsulation_efficiency_pct=None, loading_capacity=None,
             total_flow_rate=None, flow_rate_ratio=None, chip_type=None, aqueous_phase=None,
             is_synthetic=0,
             batch_or_replicate_label="cargo-swap: Cre recombinase loaded into the RNP-optimized F48 "
                                       "formulation (Discussion text, approximate value \"~6.3 um\", "
                                       "described as large and polydisperse -- no exact PDI given)"),
    ]
    n_phys_inserted, n_phys_skipped = 0, 0
    for r in phys_rows:
        if phys_exists(conn, r["formulation_id"], r["batch_or_replicate_label"]):
            n_phys_skipped += 1
            continue
        n_phys_inserted += 1
        if not args.dry_run:
            conn.execute(
                """INSERT INTO physicochemical_measurements
                   (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                    encapsulation_efficiency_pct, loading_capacity, total_flow_rate, flow_rate_ratio,
                    chip_type, aqueous_phase, is_synthetic, batch_or_replicate_label)
                   VALUES (:formulation_id, :source_dataset, :size_nm, :pdi, :zeta_potential_mv,
                           :encapsulation_efficiency_pct, :loading_capacity, :total_flow_rate,
                           :flow_rate_ratio, :chip_type, :aqueous_phase, :is_synthetic,
                           :batch_or_replicate_label)""",
                r,
            )
    print(f"  {n_phys_inserted} new rows {'would be ' if args.dry_run else ''}inserted, "
          f"{n_phys_skipped} already present (skipped).")

    if args.dry_run:
        print("\n[DRY RUN] No changes written.")
    else:
        conn.commit()
        print(f"\nCommitted: {n_inserted} experiments rows + {n_phys_inserted} physicochemical rows.")

    conn.close()


if __name__ == "__main__":
    main()