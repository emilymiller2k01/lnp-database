#!/usr/bin/env python3
"""
make_paper1_tables.py -- every table in Paper 1, as CSV and LaTeX.

Each table is read from the results CSVs produced by SLURM runs, never
recomputed inline, so a table cannot drift from the figure beside it. Each one
also prints the n it rests on: with 93 blocks and 34 folds, the block and fold
counts are the real sample size, not the 31,663 rows.

TABLES
  1  tier composition and what each tier supports
  2  the leakage grid: split x model, with fold counts
  3  feature ablation, marginal AND paired
  4  block-definition sensitivity
  5  connectivity statistics
  S1 anchor sensitivity (the spot-check, with its n)
  S2 per-endpoint-class composition

USAGE
  python analysis/make_paper1_tables.py [--out-dir results/paper1_tables]
"""

from __future__ import annotations

import argparse
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from lnp_bench import data  # noqa: E402

R = Path("results")
SPLITS = ["random", "grouped_chem", "loso_publication"]
SPLIT_LBL = {"random": "Random", "grouped_chem": "Grouped by chemistry",
             "loso_publication": "Leave one study out"}


def _read(path) -> pd.DataFrame | None:
    p = Path(path)
    return pd.read_csv(p) if p.exists() else None


def _stat(path):
    d = _read(path)
    if d is None:
        return None
    v = d.spearman_median_block.dropna()
    if not len(v):
        return None
    return dict(folds=len(v), median=v.median(), q25=v.quantile(.25),
                q75=v.quantile(.75), rows=int(d.n_test.sum()),
                blocks=int(d.n_blocks.sum()))


def table1_tiers(con) -> pd.DataFrame:
    d = pd.read_sql("""
        SELECT comparability_tier AS tier, COUNT(DISTINCT block_id) AS blocks,
               COUNT(*) AS experiments, COUNT(DISTINCT chem_id) AS lipids
        FROM experiment_standardised GROUP BY 1 ORDER BY 1""", con)
    meaning = {
        "A": "Contains a benchmark lipid; supports anchored magnitude and rank",
        "B": "8+ lipids, no benchmark; supports rank only",
        "C": "2-7 lipids, no benchmark; excluded, too few to rank reliably",
        "D": "One lipid; no contrast possible, excluded from all structure-activity work",
    }
    d["supports"] = d.tier.map(meaning)
    d["share_pct"] = (100 * d.experiments / d.experiments.sum()).round(1)
    return d


def table2_grid() -> pd.DataFrame:
    rows = []
    for model in ("gbm", "linear"):
        for s in SPLITS:
            st = _stat(R / f"reporter_luminescence_{model}_{s}_full.csv")
            sc = _stat(R / f"reporter_luminescence_{model}_{s}_full_SCRAMBLED.csv")
            if st is None:
                continue
            rows.append({
                "model": "Gradient boosting" if model == "gbm" else "Ridge",
                "split": SPLIT_LBL[s], "folds": st["folds"],
                "test rows": st["rows"], "blocks scored": st["blocks"],
                "rho (median)": round(st["median"], 3),
                "IQR": f"{st['q25']:+.3f} to {st['q75']:+.3f}",
                "rho scrambled": round(sc["median"], 3) if sc else None,
            })
    return pd.DataFrame(rows)


def table3_ablation() -> tuple[pd.DataFrame, pd.DataFrame]:
    presets = ["full", "structure_only", "formulation_only", "structure_free"]
    lbl = {"full": "Structure + formulation", "structure_only": "Structure only",
           "formulation_only": "Formulation only", "structure_free": "Formulation + context"}
    marg = []
    for p in presets:
        row = {"features": lbl[p]}
        for s in SPLITS:
            st = _stat(R / f"reporter_luminescence_gbm_{s}_{p}.csv")
            row[SPLIT_LBL[s]] = (f"{st['median']:+.3f} ({st['folds']})" if st else "-")
        marg.append(row)

    # paired: the marginal comparison is misleading because formulation-only
    # scores far fewer folds, and the folds it CAN score are the easier ones
    full = _read(R / "reporter_luminescence_gbm_loso_publication_full.csv")
    paired = []
    for p in presets[1:]:
        d = _read(R / f"reporter_luminescence_gbm_loso_publication_{p}.csv")
        if d is None or full is None:
            continue
        m = full.merge(d, on="fold", suffixes=("_f", "_a"))
        m = m[m.spearman_median_block_f.notna() & m.spearman_median_block_a.notna()]
        delta = m.spearman_median_block_f - m.spearman_median_block_a
        paired.append({
            "features removed": {"structure_only": "Formulation",
                                 "formulation_only": "Structure",
                                 "structure_free": "Structure"}[p],
            "remaining": lbl[p], "paired folds": len(m),
            "full rho": round(m.spearman_median_block_f.median(), 3),
            "ablated rho": round(m.spearman_median_block_a.median(), 3),
            "drop": round(delta.median(), 3),
            "full better in": f"{(delta > 0).sum()}/{len(m)}",
        })
    return pd.DataFrame(marg), pd.DataFrame(paired)


def table4_blocking() -> pd.DataFrame:
    order = ["coarsest", "coarser", "current", "finer", "finest"]
    lbl = {"coarsest": "Publication only", "coarser": "+ endpoint",
           "current": "+ model + cargo (used)", "finer": "+ delivery target",
           "finest": "+ dose"}
    rows = []
    for b in order:
        g = _stat(R / f"blocking_{b}_grouped_chem.csv")
        l = _stat(R / f"blocking_{b}_loso_publication.csv")
        if not (g and l):
            continue
        rows.append({"block definition": lbl[b],
                     "blocks (grouped / loso)": f"{g['blocks']} / {l['blocks']}",
                     "grouped rho": round(g["median"], 3),
                     "loso rho": round(l["median"], 3),
                     "gap": round(g["median"] - l["median"], 3)})
    return pd.DataFrame(rows)


def table5_connectivity() -> pd.DataFrame | None:
    bc = _read(R / "task_1_2" / "block_connectivity.csv")
    eu = _read(R / "task_1_2" / "endpoint_uniqueness.csv")
    if bc is None:
        return None
    bc = bc.rename(columns={"min_shared": "min shared lipids",
                            "n_components": "components",
                            "largest_blocks": "largest component (blocks)",
                            "covered": "experiments covered", "pct": "% of data"})
    if eu is not None:
        r = eu.iloc[0]
        bc.attrs["note"] = (
            f"{int(r.in_exactly_one_publication)} of {int(r.distinct_endpoint_names)} "
            f"mRNA endpoint names ({r.pct_in_one_publication}%) appear in exactly one "
            f"publication.")
    return bc


_TEX_ESCAPE = {"&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_",
               "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}",
               "^": r"\textasciicircum{}"}


def _esc(v) -> str:
    """Escape a cell for LaTeX.

    Hand-rolled rather than pandas' to_latex, which routes through Styler and so
    requires jinja2 -- a dependency not worth adding to the analysis environment
    for six tables.
    """
    s = "" if v is None or (isinstance(v, float) and np.isnan(v)) else str(v)
    return "".join(_TEX_ESCAPE.get(c, c) for c in s)


def to_latex(df: pd.DataFrame, caption: str, label: str) -> str:
    cols = " & ".join(f"\\textbf{{{_esc(c)}}}" for c in df.columns) + r" \\"
    body = "\n".join(" & ".join(_esc(v) for v in row) + r" \\"
                     for row in df.itertuples(index=False))
    note = df.attrs.get("note", "")
    note_line = f"\n\\par\\smallskip\\footnotesize {_esc(note)}" if note else ""
    return (f"\\begin{{table}}[htbp]\n\\centering\n\\caption{{{_esc(caption)}}}\n"
            f"\\label{{{label}}}\n\\footnotesize\n"
            f"\\begin{{tabular}}{{{'l' * len(df.columns)}}}\n\\toprule\n"
            f"{cols}\n\\midrule\n{body}\n\\bottomrule\n\\end{{tabular}}"
            f"{note_line}\n\\end{{table}}\n")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default="results/paper1_tables")
    a = ap.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    data.verify()
    con = sqlite3.connect(f"file:{data.DEFAULT_DB}?mode=ro", uri=True)

    tex = []
    specs = [
        ("table1_tiers", table1_tiers(con),
         "Comparability tiers and what each supports.", "tab:tiers"),
        ("table2_leakage_grid", table2_grid(),
         "Within-block Spearman by split and model class, with scrambled-label "
         "controls. Luminescence endpoints only.", "tab:grid"),
    ]
    marg, paired = table3_ablation()
    specs += [
        ("table3a_ablation_marginal", marg,
         "Feature ablation, marginal. Fold counts in parentheses.", "tab:ablation_marginal"),
        ("table3b_ablation_paired", paired,
         "Feature ablation, paired on folds both configurations scored.", "tab:ablation_paired"),
        ("table4_blocking", table4_blocking(),
         "Sensitivity to the block definition.", "tab:blocking"),
    ]
    conn = table5_connectivity()
    if conn is not None:
        specs.append(("table5_connectivity", conn,
                      "Block connectivity through shared lipids.", "tab:connectivity"))
    anc = _read(R / "task_1_3" / "anchor_sensitivity.csv")
    if anc is not None:
        specs.append(("tableS1_anchor_sensitivity", anc,
                      "Anchor sensitivity spot-check on the six tier-A blocks holding "
                      "more than one reference lipid and at least ten rows.",
                      "tab:anchor"))

    for name, df, cap, lab in specs:
        if df is None or df.empty:
            print(f"  skip  {name} (no data)")
            continue
        df.to_csv(out / f"{name}.csv", index=False)
        tex.append(to_latex(df, cap, lab))
        print(f"  ok    {name}  ({len(df)} rows)")
        if df.attrs.get("note"):
            print(f"        note: {df.attrs['note']}")

    (out / "paper1_tables.tex").write_text("\n".join(tex))
    print(f"\nwrote {len(tex)} tables to {out}/ (CSV + paper1_tables.tex)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
