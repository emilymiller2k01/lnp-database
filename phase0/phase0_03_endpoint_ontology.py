#!/usr/bin/env python3
"""
phase0_03_endpoint_ontology.py  --  Phase 0, step 3: the endpoint ontology.

WHY THIS EXISTS:
  The database already maps free-text context onto controlled vocabularies:
  model_type_clean, delivery_target_clean, cargo_class. It does not do the
  same for the OUTCOME. There are 678 distinct value_name strings, of which
  269 of the 273 mRNA ones appear in exactly one publication. Nothing can be
  pooled, ranked or compared until those strings carry structured meaning.

  Two of the fields below are load-bearing and easy to get silently wrong:

  higher_is_better -- silencing, knockdown, ED50, IC50, viral load and CFU all
      invert. Pool a silencing endpoint with an expression endpoint without
      flipping one, and every downstream ranking is wrong in a way that is
      almost invisible.
  scale_type       -- percent editing is bounded [0,100]; luminescence is
      unbounded and log-normal; ED50 is a dose. They need different
      transforms before any standardisation.

METHOD:
  An ordered rule list, specific patterns before general ones. Rules are
  deliberately conservative: anything that does not match cleanly is left
  unclassified and written to a review CSV rather than guessed at. The point
  is a trustworthy mapping, not a complete one.

USAGE:
  python phase0_03_endpoint_ontology.py DB                # dry run + coverage report
  python phase0_03_endpoint_ontology.py DB --write
  # unmatched strings land in phase0_endpoint_unmapped.csv for hand-classification
"""

import argparse
import csv
import re
import sqlite3
from collections import Counter

SCHEMA = """
CREATE TABLE IF NOT EXISTS endpoint_ontology (
    value_name          TEXT PRIMARY KEY,
    endpoint_class      TEXT,
    modality            TEXT,
    higher_is_better    INTEGER,   -- 1 / 0 / NULL when genuinely unknown
    scale_type          TEXT,      -- ratio | bounded_pct | log_ratio | dose | count | ordinal
    normalisation_state TEXT,      -- raw | within_study_normalised | relative_to_control
    reference_condition TEXT,
    rule_applied        TEXT,      -- provenance: which rule fired
    redundant_with      TEXT,      -- names the primary endpoint this re-encodes
    needs_review        INTEGER DEFAULT 0
);
"""

# Endpoints that re-encode another endpoint of the SAME measurement. They are
# kept in the database (every row must stay traceable to its source file) but
# excluded from the modelling layer, because leaving them in double-counts the
# measurement and, worse, leaks: y1 and raw_plate_hit hold identical values for
# the same 572 lipids but sit under different source_datasets, so a
# leave-one-study-out split puts one in train and the other in test.
REDUNDANT = {
    "y2": "y1",              # binarisation: y2 == (y1 >= 2), 76+13 = 89 positives
    "raw_plate_hit": "y1",   # same 0-3 tier, loaded from the wide-format file
}

# (rule_name, regex, endpoint_class, modality, higher_is_better, scale_type)
# Order matters: first match wins.
RULES = [
    # --- statistical annotations, not measurements: classified so they are
    #     explicitly excluded rather than sitting in the review pile forever
    ("statistic",      r"p_value|\bp-?value\b|significant_at|_pvalue", "statistical_annotation",
                       "derived", None, "ordinal"),

    # --- physicochemical readouts that live in experiments rather than phys_meas
    ("pka",            r"\bpka\b|apparent lipid pka", "physicochemical_pka", "titration", None, "ratio"),
    ("dls_size",       r"\bdiameter\b|\bDLS\b|particle size|\bz-?ave", "physicochemical_size", "DLS", None, "ratio"),
    ("zeta",           r"zeta[_ ]?potential", "physicochemical_zeta", "electrophoresis", None, "ratio"),
    ("pdi_exp",        r"\bPDI\b|polydispersity", "physicochemical_pdi", "DLS", 0, "bounded_pct"),

    # --- potency expressed as a dose: LOWER is better
    ("ed50",           r"\bED50\b|\bIC50\b|\bED-?50\b", "potency_dose", "dose_response", 0, "dose"),

    # --- gene silencing / knockdown: LOWER remaining signal is better delivery
    ("silencing",      r"silenc|knock[- ]?down|knockdown", "gene_silencing", "reporter", 0, "bounded_pct"),

    # --- gene editing
    ("editing",        r"editing[_ ]?efficiency|indel|\bTIDE\b|gene correction|knock[- ]?out|"
                       r"tdTom(ato)?\+|% ?tdTom|base edit|prime edit", "editing_efficiency",
                       "sequencing_or_flow", 1, "bounded_pct"),

    # --- pathogen burden and host survival
    ("cfu",            r"\bCFU\b|viable .*cells", "bacterial_burden", "plating", 0, "count"),
    ("viral_load",     r"RNA copies|viral load|viremia|\bPFU\b", "pathogen_load", "qPCR", 0, "count"),
    ("survival",       r"% ?survival|survival at", "survival", "observation", 1, "bounded_pct"),

    # --- immunogenicity
    ("antibody",       r"\bIgG\b|neutralizing|\bPRNT\b|\bRVP\b|endpoint dilution titer|antibody",
                       "immunogenicity_antibody", "serology", 1, "log_ratio"),
    ("t_cell",         r"CD8|CD4|tetramer|SIINFEKL|T cells \(%\)", "immunogenicity_cellular",
                       "flow_cytometry", 1, "bounded_pct"),

    # --- toxicity / tolerability
    ("hemolysis",      r"hemolysis|haemolysis", "toxicity", "assay", 0, "bounded_pct"),
    ("viability",      r"viability|cytotox|\bALT\b|\bAST\b|body ?weight", "toxicity", "assay", 1, "bounded_pct"),

    # --- biodistribution and barcoding
    ("barcode",        r"barcode", "biodistribution_barcode", "sequencing", 1, "log_ratio"),
    ("biodist",        r"biodistribution|radiant efficiency|injected dose|%ID|accumulation",
                       "biodistribution", "imaging", 1, "ratio"),

    # --- protein output
    # 'adundance' is a typo present in the source data (protein_adundance_normalized,
    # 766 experiments) -- matched deliberately rather than corrected in place,
    # so the raw value_name stays traceable to its source.
    ("protein_serum",  r"serum .*(protein|mg_mL|ug/mL)|hEPO|\bTTR\b|hAlb|albumin|"
                       r"protein concentration|micro-?BCA|protein[_ ]?a[bd]undance|"
                       r"peptide abundance", "protein_abundance", "immunoassay", 1, "ratio"),

    # --- iPhos ordinal activity tiers (Sanofi-Public/LipoBART, data/iphos_*.csv)
    #     iphos_targets.csv is a 44-lipid x 13-plate matrix of 0-3 tiers.
    #     y1 IS that tier (identical distribution: 189/294/76/13), and
    #     y2 = (y1 >= 2) -- 76+13 = 89 = y2's positive count. raw_plate_hit is
    #     the same variable loaded a second time from the wide-format file.
    #     Higher = more active: rarity rises with the value, y2 takes the top
    #     two tiers as its positive training label, and the repository frames
    #     the task as predicting high-transfection LNPs. Treated as discretised
    #     luminescence, consistent with the other *_discretized endpoints.
    ("iphos_tier",     r"^y1$|^y2$|^raw_plate_hit$", "reporter_luminescence",
                       "luminescence", 1, "ordinal"),

    # --- reporter readouts (most general, so late)
    ("luminescence",   r"luminescen|luciferase|\bFLuc\b|\bRLU\b", "reporter_luminescence",
                       "luminescence", 1, "log_ratio"),
    ("fluorescence",   r"fluorescen|\bGFP\b|EGFP|mCherry|\bMFI\b|Cy5|AF647|\bDiR\b|"
                       r"mean_fluorescence", "reporter_fluorescence", "fluorescence", 1, "ratio"),
    ("uptake",         r"\buptake\b|\+ ?cells|positive cells|pct_of_", "cell_uptake",
                       "flow_cytometry", 1, "bounded_pct"),
]

NORMALISED = re.compile(r"normali[sz]ed|relative to|fold[- ]change|_norm\b|vs\.? control", re.I)
DISCRETE = re.compile(r"discretized|discretised|significant_at|raw_plate_hit", re.I)


MAGNITUDE_LIMIT = 50.0   # |value| past this cannot be a log (see phase0_qa_scale_type.py)


def correct_scale_from_values(rows, stats, threshold=100.0):
    """Override a name-derived `log_ratio` when the VALUES say otherwise.

    The rules above infer scale_type from the endpoint's name, which is wrong
    whenever a modality is reported both logged and raw. Luminescence is the
    clearest case: `log luminescence` and `luminescence_normalized` run about
    -3 to +3 and really are logged, while `Fluc expression (RLU/mg protein),
    liver` runs from 1.5 million to 37 million and is raw relative light units.
    Antibody titres are the same -- `log_ratio` by name, but recorded as raw
    dilution titres from 512 to 540,000.

    This matters because step 4 treats a `log_ratio` endpoint as already-logged
    and computes `anchor_relative` by SUBTRACTING the anchor instead of
    dividing. Applied to raw values that produces differences in the tens of
    millions sitting in the same column as values between -3 and +3. A
    rank-based analysis hides it completely, since ranks are invariant to the
    error; only a magnitude-sensitive analysis exposes it.

    Heuristic: an endpoint declared log_ratio whose values are strictly
    positive and span more than `threshold`-fold is not logged. Reclassified as
    'ratio', with the override recorded in rule_applied so it stays auditable.
    """
    corrected = []
    for i, r in enumerate(rows):
        name, cls, modality, hib, scale, norm, ref, rule, redundant, review = r
        if scale != "log_ratio":
            continue
        st = stats.get(name)
        if not st:
            continue
        vmin, vmax, n_neg = st
        big = max(abs(vmin or 0), abs(vmax or 0))
        if big <= MAGNITUDE_LIMIT and (n_neg > 0 or vmin is None or vmin <= 0):
            continue                      # spans both signs, modest range: a log
        if big > MAGNITUDE_LIMIT or (vmin and vmin > 0 and vmax / vmin > threshold):
            rows[i] = (name, cls, modality, hib, "ratio", norm, ref,
                       f"{rule}+scale_corrected_from_values", redundant, review)
            corrected.append((name, vmin, vmax))
    return corrected


def classify(name):
    for rule, pat, cls, modality, hib, scale in RULES:
        if re.search(pat, name, re.I):
            norm = "within_study_normalised" if NORMALISED.search(name) else "raw"
            if DISCRETE.search(name):
                scale = "ordinal"
            return dict(endpoint_class=cls, modality=modality, higher_is_better=hib,
                        scale_type=scale, normalisation_state=norm, rule_applied=rule,
                        needs_review=0)
    return dict(endpoint_class=None, modality=None, higher_is_better=None,
                scale_type=None, normalisation_state=None, rule_applied=None, needs_review=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--unmapped-csv", default="phase0_endpoint_unmapped.csv")
    args = ap.parse_args()

    con = sqlite3.connect(args.db_path)
    names = con.execute("""SELECT value_name, COUNT(*) n, COUNT(DISTINCT publication_id) pubs
                           FROM experiments WHERE value_name IS NOT NULL
                           GROUP BY 1 ORDER BY n DESC""").fetchall()
    # value ranges, so scale_type can be checked against the data rather than
    # trusted from the name
    stats = {r[0]: (r[1], r[2], r[3]) for r in con.execute(
        """SELECT value_name, MIN(value), MAX(value),
                  SUM(CASE WHEN value < 0 THEN 1 ELSE 0 END)
           FROM experiments WHERE value IS NOT NULL GROUP BY 1""")}
    print(f"distinct value_name strings: {len(names)}")

    mapped, unmapped, rows = 0, [], []
    exp_mapped = exp_total = 0
    cls_counter, exp_by_class = Counter(), Counter()
    for name, n, pubs in names:
        r = classify(name)
        rows.append((name, r["endpoint_class"], r["modality"], r["higher_is_better"],
                     r["scale_type"], r["normalisation_state"], None,
                     r["rule_applied"], REDUNDANT.get(name), r["needs_review"]))
        exp_total += n
        if r["needs_review"]:
            unmapped.append((name, n, pubs))
        else:
            mapped += 1
            exp_mapped += n
            cls_counter[r["endpoint_class"]] += 1
            exp_by_class[r["endpoint_class"]] += n

    corrected = correct_scale_from_values(rows, stats)
    if corrected:
        print(f"scale_type corrected from values: {len(corrected)} endpoints "
              f"(declared log_ratio, values say raw)")
        for nm, lo, hi in sorted(corrected, key=lambda x: -(x[2] / max(x[1], 1e-9)))[:5]:
            print(f"    {nm[:62]:64s} {lo:,.2f} .. {hi:,.2f}")
        print()

    print(f"mapped: {mapped}/{len(names)} strings "
          f"({exp_mapped:,}/{exp_total:,} experiments = {100*exp_mapped/exp_total:.1f}%)")
    print(f"classes used: {len(cls_counter)}")
    print("\n  class                        strings  experiments")
    for cls, c in exp_by_class.most_common():
        print(f"  {cls:28s} {cls_counter[cls]:6d}  {c:11,d}")

    with open(args.unmapped_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["value_name", "n_experiments", "n_publications",
                    "endpoint_class", "modality", "higher_is_better",
                    "scale_type", "normalisation_state"])
        for name, n, pubs in sorted(unmapped, key=lambda x: -x[1]):
            w.writerow([name, n, pubs, "", "", "", "", ""])
    print(f"\nunmapped: {len(unmapped)} strings "
          f"({exp_total-exp_mapped:,} experiments) -> {args.unmapped_csv}")
    for name, n, pubs in sorted(unmapped, key=lambda x: -x[1])[:10]:
        print(f"    {n:6d}  {name[:88]}")

    if not args.write:
        print("\nDRY RUN -- nothing written. Re-run with --write to apply.")
        return
    con.executescript(SCHEMA)
    # CREATE TABLE IF NOT EXISTS is a no-op on a table built by an earlier run,
    # so new columns have to be migrated in explicitly.
    existing = {r[1] for r in con.execute("PRAGMA table_info(endpoint_ontology)")}
    for col, decl in (("redundant_with", "TEXT"),):
        if col not in existing:
            con.execute(f"ALTER TABLE endpoint_ontology ADD COLUMN {col} {decl}")
            print(f"migrated: added endpoint_ontology.{col}")
    con.executemany("""INSERT OR REPLACE INTO endpoint_ontology
        (value_name, endpoint_class, modality, higher_is_better, scale_type,
         normalisation_state, reference_condition, rule_applied, redundant_with, needs_review)
        VALUES (?,?,?,?,?,?,?,?,?,?)""", rows)
    con.commit()
    print(f"\nendpoint_ontology written: "
          f"{con.execute('SELECT COUNT(*) FROM endpoint_ontology').fetchone()[0]} rows")
    for name, primary in REDUNDANT.items():
        print(f"  flagged redundant: {name} -> re-encodes {primary} (excluded from step 4)")
    con.close()


if __name__ == "__main__":
    main()
