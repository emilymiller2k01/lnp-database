"""Two addenda: a coverage-threshold sweep for A2, and experiment-preservation
counts for the A4 resolution policy."""
import sqlite3, warnings, sys
from collections import defaultdict
import numpy as np, pandas as pd
from scipy.stats import t as tdist
import statsmodels.formula.api as smf
warnings.filterwarnings("ignore")
sys.path.insert(0, "/iridisfs/home/em3g20/lnp/analysis/reviewer_round")
from reviewer_response_analyses import (cargo_groups, phys_table, prepare,
                                        fit_re, line, MEASURES, ro)

con = ro("/scratch/em3g20/lnp_data/lnp.db")

print("=" * 78)
print("ADDENDUM 1  characterisation-coverage threshold sweep, particle size")
print("=" * 78)
cov = pd.read_sql(
    """SELECT f.source_dataset, COUNT(*) n_form,
              SUM(CASE WHEN p.formulation_id IS NOT NULL THEN 1 ELSE 0 END) n_char
       FROM formulations f
       LEFT JOIN (SELECT DISTINCT formulation_id FROM physicochemical_measurements) p
              ON p.formulation_id=f.formulation_id GROUP BY 1""", con)
cov["frac"] = cov.n_char / cov.n_form
grp = cargo_groups(con); phys = phys_table(con)
df = phys.merge(grp, on="formulation_id")
d = prepare(df, "size_nm", True)
allf = pd.read_sql("SELECT formulation_id FROM formulations", con).merge(grp, on="formulation_id")
charset = set(pd.read_sql("SELECT DISTINCT formulation_id FROM physicochemical_measurements", con).formulation_id)
allf["ch"] = allf.formulation_id.isin(charset)

for thr in [0.0, 0.25, 0.50, 0.75, 0.90, 1.00]:
    keep = cov.loc[cov.frac >= thr, "source_dataset"]
    sub = d[d.source_dataset.isin(keep)]
    af = allf[allf.formulation_id.isin(
        pd.read_sql("SELECT formulation_id FROM formulations WHERE source_dataset IN ({})".format(
            ",".join("?" * len(keep))), con, params=list(keep)).formulation_id)]
    asym = af.groupby("cargo", observed=True).ch.mean()
    tag = f"coverage >= {thr:.0%}"
    if sub.cargo.nunique() < 2 or sub.source_dataset.nunique() < 2:
        print(f"  {tag:22s} not identified"); continue
    r = fit_re(sub, True)
    print(f"  {tag:22s} src={r['n_sources']:2d} n={r['n']:4d} "
          f"beta={r['beta']:+.4f} fold={r['fold']:.3f} "
          f"[{r['fold_lo']:.3f},{r['fold_hi']:.3f}] p={r['p']:.4f}  "
          f"| characterised share  mRNA {asym.get('mRNA', float('nan')):.3f} "
          f"RNP {asym.get('RNP', float('nan')):.3f}")

print()
print("=" * 78)
print("ADDENDUM 2  experiments attached to rows the resolution policy collapses")
print("=" * 78)
TOL = 0.5
AGG = {"lnpdb", "lnp_ml", "lnp_atlas", "swisslipids", "agile_candidates",
       "agile_finetune", "iphos_multiclass", "iphos_targets"}
f = pd.read_sql(
    """SELECT fo.formulation_id, fo.source_dataset, p.year AS pub_year,
              li.inchi_key ion_key, lh.inchi_key help_key, lp.inchi_key peg_key,
              ls.inchi_key sterol_key, fo.ionizable_mol_pct, fo.helper_mol_pct,
              fo.sterol_mol_pct, fo.peg_mol_pct,
              CASE WHEN ph.formulation_id IS NOT NULL THEN 1 ELSE 0 END has_phys,
              (SELECT COUNT(*) FROM experiments e WHERE e.formulation_id=fo.formulation_id) n_exp
       FROM formulations fo
       LEFT JOIN publications p ON p.publication_id=fo.publication_id
       LEFT JOIN lipids li ON li.lipid_id=fo.ionizable_lipid_id
       LEFT JOIN lipids lh ON lh.lipid_id=fo.helper_lipid_id
       LEFT JOIN lipids lp ON lp.lipid_id=fo.peg_lipid_id
       LEFT JOIN lipids ls ON ls.lipid_id=fo.sterol_lipid_id
       LEFT JOIN (SELECT DISTINCT formulation_id FROM physicochemical_measurements) ph
              ON ph.formulation_id=fo.formulation_id""", con)
mk = lambda v: "NA" if pd.isna(v) else str(int(round(float(v) / TOL)))
f["k"] = (f.ion_key.fillna("NA") + "|" + f.help_key.fillna("NA") + "|"
          + f.peg_key.fillna("NA") + "|" + f.sterol_key.fillna("NA") + "|"
          + f.ionizable_mol_pct.map(mk) + "|" + f.helper_mol_pct.map(mk) + "|"
          + f.sterol_mol_pct.map(mk) + "|" + f.peg_mol_pct.map(mk))
m = f[f.ion_key.notna()]
sizes = m.groupby("k").size()
dup = m[m.k.isin(sizes[sizes > 1].index)]
def rank(r):
    try: yr = int(r.pub_year)
    except (TypeError, ValueError): yr = 9999
    return (1 if r.source_dataset in AGG else 0, -int(r.has_phys),
            -int(r.n_exp > 0), yr, r.formulation_id)
kept, removed = [], []
for _, mem in dup.groupby("k"):
    o = sorted(mem.itertuples(index=False), key=rank)
    kept.append(o[0].formulation_id); removed.extend(x.formulation_id for x in o[1:])
rem = dup[dup.formulation_id.isin(set(removed))]
print(f"  rows collapsed:                      {len(removed)}")
print(f"  experiments attached to those rows:  {int(rem.n_exp.sum())}")
print(f"  (these re-point to the representative; no experiment is discarded)")
print(f"  total experiments in the database:   "
      f"{pd.read_sql('SELECT COUNT(*) n FROM experiments', con).n.iloc[0]}")
print(f"  phys records on collapsed rows:      "
      f"{pd.read_sql('SELECT COUNT(*) n FROM physicochemical_measurements WHERE formulation_id IN ({})'.format(','.join(['?']*len(removed))), con, params=removed).n.iloc[0]}")
print(f"  duplicate sets whose members disagree on cargo_class: ", end="")
cc = pd.read_sql("SELECT formulation_id, GROUP_CONCAT(DISTINCT cargo_class) cc "
                 "FROM experiments GROUP BY 1", con).set_index("formulation_id").cc
dis = 0
for k_, mem in dup.groupby("k"):
    vals = {cc.get(x) for x in mem.formulation_id if cc.get(x) is not None}
    if len(vals) > 1: dis += 1
print(f"{dis} of {dup.k.nunique()}")
con.close()
