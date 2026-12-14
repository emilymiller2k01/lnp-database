#!/usr/bin/env python3
"""
reviewer_response_analyses.py

Five analyses added in response to reviewer comments on Paper 1 (the database
paper). Each is self-contained and prints a labelled block; all five share the
preprocessing of mixed_effects_cargo_contrast.py / matched_and_loso_sensitivity.py
(one median per formulation, particle size on log10, mutually exclusive cargo
grouping) so every number is directly comparable to the published tables.

A1  JOINT MODEL -- cargo and mixing method as joint fixed predictors.
    Discussion 4.2 says such a model "would be needed to separate them fully";
    the reviewer asks for it. Fits y ~ cargo + mixing + (1 | source_dataset)
    and reports the cargo coefficient with and without the mixing term.

A2  CHARACTERISATION-COMPLETE SOURCES -- the 2.7%-vs-59.8% asymmetry is the
    opening for "you are comparing two different literatures". Restricting to
    sources that characterise every formulation they contribute removes the
    asymmetry by construction; the question is whether the size contrast
    survives the restriction.

A3  UNLABELED CARGO CLASS -- 2,092 experiments carry cargo_class='unlabeled'.
    Reports which sources they come from, what those sources' actual cargo is,
    how many of their formulations carry any physicochemical record, and refits
    the size model with every unlabeled-only formulation forced into the mRNA
    arm as a worst case.

A4  DUPLICATE RESOLUTION -- formulation_crossref flags candidate duplicates
    rather than merging. Counts the flagged pairs and the connected components
    they form, and applies a default resolution policy (keep one representative
    per component, preferring the most primary source, then the one carrying
    physicochemical characterisation, then the earliest publication year) to
    report how many formulations a resolved view would hold.

A5  COUNT RECONCILIATION -- the 25,538 (Methods 2.7.4) vs 25,533 (Figure S1)
    ionizable-lipid discrepancy, and the source-table denominator.

USAGE:
  python reviewer_response_analyses.py /scratch/em3g20/lnp_data/lnp.db
"""

import argparse
import sqlite3
import sys
import warnings
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import t as tdist

import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
pd.set_option("display.width", 200)

MEASURES = {
    "size_nm": ("Particle size (nm)", True),
    "pdi": ("PDI", False),
    "zeta_potential_mv": ("Zeta potential (mV)", False),
    "encapsulation_efficiency_pct": ("Encapsulation efficiency (%)", False),
}

RULE = "=" * 78


def ro(db):
    return sqlite3.connect(f"file:{db}?mode=ro", uri=True)


# ----------------------------------------------------------------- shared load
def cargo_groups(con, treat_unlabeled_as_mrna=False):
    """Mutually exclusive mRNA/RNP grouping, exactly as published.

    With treat_unlabeled_as_mrna, a formulation whose only linked experiments
    are cargo_class='unlabeled' is additionally placed in the mRNA arm. This is
    the worst case for the published contrast: the unlabeled records are mostly
    siRNA-era SAR papers and iPhos plate targets, so calling them mRNA
    overstates the mRNA arm rather than understating it.
    """
    grp = pd.read_sql(
        """SELECT f.formulation_id,
                  MAX(CASE WHEN e.cargo_class='mRNA'      THEN 1 ELSE 0 END) AS is_m,
                  MAX(CASE WHEN e.cargo_class='RNP'       THEN 1 ELSE 0 END) AS is_r,
                  MAX(CASE WHEN e.cargo_class='unlabeled' THEN 1 ELSE 0 END) AS is_u,
                  COUNT(*) AS n_exp
           FROM formulations f
           JOIN experiments e ON e.formulation_id = f.formulation_id
           GROUP BY 1""",
        con,
    )
    cargo = np.where(
        (grp.is_m == 1) & (grp.is_r == 0), "mRNA",
        np.where((grp.is_r == 1) & (grp.is_m == 0), "RNP", None),
    )
    if treat_unlabeled_as_mrna:
        only_unlab = (grp.is_u == 1) & (grp.is_m == 0) & (grp.is_r == 0)
        cargo = np.where(pd.isna(cargo) & only_unlab, "mRNA", cargo)
    grp["cargo"] = cargo
    return grp.dropna(subset=["cargo"])[["formulation_id", "cargo"]]


def phys_table(con):
    return pd.read_sql(
        """SELECT formulation_id, source_dataset, size_nm, pdi,
                  zeta_potential_mv, encapsulation_efficiency_pct
           FROM physicochemical_measurements""",
        con,
    )


def prepare(df, col, uselog):
    d = df[["cargo", "source_dataset", "formulation_id", col]].dropna()
    d = d.groupby(["cargo", "source_dataset", "formulation_id"], as_index=False)[col].median()
    d["y"] = np.log10(d[col]) if uselog else d[col]
    d["cargo"] = pd.Categorical(d.cargo, categories=["mRNA", "RNP"])
    return d


def fit_re(d, uselog, extra=None):
    """Random intercept on source with a cluster-df t-test, as published.

    extra: additional fixed-effect terms appended to the formula.
    """
    n_src = d.source_dataset.nunique()
    formula = "y ~ cargo" + (" + " + extra if extra else "")
    mm = smf.mixedlm(formula, data=d, groups=d.source_dataset).fit(reml=True)
    key = "cargo[T.RNP]"
    beta, se = mm.params[key], mm.bse[key]
    dfc = max(n_src - 2, 1)
    crit = tdist.ppf(0.975, dfc)
    var_g = float(mm.cov_re.iloc[0, 0])
    out = {
        "n": len(d), "n_sources": n_src, "beta": beta, "se": se,
        "ci_lo": beta - crit * se, "ci_hi": beta + crit * se,
        "p": 2 * tdist.sf(abs(beta / se), dfc), "df": dfc,
        "icc": var_g / (var_g + float(mm.scale)),
        "model": mm,
    }
    if uselog:
        out["fold"] = 10 ** beta
        out["fold_lo"] = 10 ** out["ci_lo"]
        out["fold_hi"] = 10 ** out["ci_hi"]
    return out


def line(tag, r, uselog):
    s = (f"  {tag:46s} n={r['n']:4d} src={r['n_sources']:2d} "
         f"beta={r['beta']:+.4f} [{r['ci_lo']:+.4f},{r['ci_hi']:+.4f}] "
         f"p={r['p']:.4f} ICC={r['icc']:.3f}")
    if uselog:
        s += f"\n  {'':46s} fold={r['fold']:.3f} [{r['fold_lo']:.3f},{r['fold_hi']:.3f}]"
    return s


# -------------------------------------------------------------------------- A1
def a1_joint_model(con):
    print(f"\n{RULE}\nA1  JOINT MODEL: cargo AND mixing method as fixed predictors\n{RULE}")
    grp = cargo_groups(con)
    phys = phys_table(con)
    mix = pd.read_sql(
        "SELECT formulation_id, mixing_method_clean FROM formulations", con)
    mix["mixing_method_clean"] = (
        mix.mixing_method_clean.replace("", np.nan))
    df = phys.merge(grp, on="formulation_id").merge(mix, on="formulation_id", how="left")

    for col, (name, uselog) in MEASURES.items():
        d = prepare(df.assign(mm=df.mixing_method_clean), col, uselog)
        # re-attach mixing (prepare() drops it)
        d = d.merge(mix, on="formulation_id", how="left")
        print(f"\n-- {name}")
        print("   mixing-method availability and cross-tabulation with cargo:")
        d["mixing"] = d.mixing_method_clean.fillna("<unreported>")
        ct = pd.crosstab(d.mixing, d.cargo)
        print(ct.to_string().replace("\n", "\n     ").rjust(0).replace(
            ct.to_string().split("\n")[0], ct.to_string().split("\n")[0]))
        # collapse rare levels so the fixed effect is estimable
        keep = ct.sum(axis=1)
        rare = keep[keep < 10].index.tolist()
        d["mixing_c"] = np.where(d.mixing.isin(rare), "other", d.mixing)
        n_lev = d.mixing_c.nunique()
        print(f"   levels after collapsing <10-record methods to 'other': {n_lev} "
              f"({sorted(d.mixing_c.unique())})")

        base = fit_re(d, uselog)
        print("  cargo only (published specification):")
        print(line("y ~ cargo + (1|source)", base, uselog))
        if n_lev < 2:
            print("   only one mixing level present; joint model not identified")
            continue
        joint = fit_re(d, uselog, extra="C(mixing_c)")
        print("  joint model:")
        print(line("y ~ cargo + mixing + (1|source)", joint, uselog))
        mmod = joint["model"]
        print("   mixing-method coefficients (reference = "
              f"{sorted(d.mixing_c.unique())[0]}):")
        for k in mmod.params.index:
            if k.startswith("C(mixing_c)"):
                print(f"     {k:44s} {mmod.params[k]:+.4f} "
                      f"(SE {mmod.bse[k]:.4f}, Wald p={mmod.pvalues[k]:.4f})")
        shift = joint["beta"] - base["beta"]
        print(f"   change in cargo coefficient on adding mixing: {shift:+.4f} "
              f"({100 * shift / base['beta']:+.1f}% of the cargo-only estimate)")

        # restricted to records with a reported mixing method
        dr = d[d.mixing != "<unreported>"]
        if dr.cargo.nunique() == 2 and dr.source_dataset.nunique() > 1:
            rr = fit_re(dr, uselog)
            print("  reported-mixing records only, cargo only:")
            print(line("y ~ cargo + (1|source), mixing reported", rr, uselog))
            if dr.mixing_c.nunique() > 1:
                rj = fit_re(dr, uselog, extra="C(mixing_c)")
                print("  reported-mixing records only, joint:")
                print(line("y ~ cargo + mixing + (1|source)", rj, uselog))


# -------------------------------------------------------------------------- A2
def a2_characterisation_complete(con):
    print(f"\n{RULE}\nA2  CHARACTERISATION-COMPLETE SOURCES\n{RULE}")
    cov = pd.read_sql(
        """SELECT f.source_dataset,
                  COUNT(*) AS n_form,
                  SUM(CASE WHEN p.formulation_id IS NOT NULL THEN 1 ELSE 0 END) AS n_char
           FROM formulations f
           LEFT JOIN (SELECT DISTINCT formulation_id FROM physicochemical_measurements) p
                  ON p.formulation_id = f.formulation_id
           GROUP BY 1""",
        con,
    )
    cov["frac"] = cov.n_char / cov.n_form
    cov = cov.sort_values("frac", ascending=False)
    print("\nper-source characterisation coverage (formulations with >=1 phys record):")
    print(cov.to_string(index=False))
    complete = cov.loc[cov.frac == 1.0, "source_dataset"].tolist()
    print(f"\nsources characterising 100% of what they contribute: {len(complete)}")
    print(f"  {complete}")

    grp = cargo_groups(con)
    phys = phys_table(con)
    df = phys.merge(grp, on="formulation_id")

    # overall asymmetry, for the record
    allf = pd.read_sql("SELECT formulation_id FROM formulations", con).merge(grp, on="formulation_id")
    charset = set(pd.read_sql(
        "SELECT DISTINCT formulation_id FROM physicochemical_measurements", con).formulation_id)
    allf["characterised"] = allf.formulation_id.isin(charset)
    print("\nasymmetry in the published grouping:")
    print(allf.groupby("cargo", observed=True).characterised.agg(
        ["size", "sum", "mean"]).to_string())

    for col, (name, uselog) in MEASURES.items():
        d = prepare(df, col, uselog)
        sub = d[d.source_dataset.isin(complete)]
        print(f"\n-- {name}")
        if sub.cargo.nunique() < 2 or sub.source_dataset.nunique() < 2:
            print("   restriction leaves <2 cargo groups or <2 sources; not identified")
            continue
        full = fit_re(d, uselog)
        rest = fit_re(sub, uselog)
        print(line("all sources (published)", full, uselog))
        print(line("characterisation-complete sources only", rest, uselog))
        a = sub.groupby("cargo", observed=True).size()
        print(f"   arm sizes after restriction: {a.to_dict()}")
        # the asymmetry inside the restricted set, by construction 100%/100%
        dropped = sorted(set(d.source_dataset) - set(sub.source_dataset))
        print(f"   sources dropped by the restriction ({len(dropped)}): {dropped}")


# -------------------------------------------------------------------------- A3
def a3_unlabeled(con):
    print(f"\n{RULE}\nA3  THE UNLABELED CARGO CLASS\n{RULE}")
    u = pd.read_sql(
        """SELECT source_dataset,
                  COUNT(*) AS n_experiments,
                  COUNT(DISTINCT formulation_id) AS n_formulations
           FROM experiments WHERE cargo_class='unlabeled'
           GROUP BY 1 ORDER BY n_experiments DESC""",
        con,
    )
    print("\nunlabeled experiments by source:")
    print(u.to_string(index=False))
    print(f"  total experiments: {u.n_experiments.sum()}")

    ct = pd.read_sql(
        """SELECT COALESCE(cargo_type,'<NULL>') AS cargo_type, COUNT(*) n
           FROM experiments WHERE cargo_class='unlabeled' GROUP BY 1 ORDER BY n DESC""",
        con,
    )
    print("\nverbatim cargo_type strings behind the unlabeled class:")
    print(ct.to_string(index=False))

    # how many unlabeled-only formulations carry any physicochemical record
    q = pd.read_sql(
        """WITH cls AS (
             SELECT formulation_id,
                    MAX(cargo_class='mRNA')      AS m,
                    MAX(cargo_class='RNP')       AS r,
                    MAX(cargo_class='unlabeled') AS u
             FROM experiments GROUP BY 1)
           SELECT COUNT(*) AS n_unlabeled_only,
                  SUM(CASE WHEN p.formulation_id IS NOT NULL THEN 1 ELSE 0 END)
                    AS n_with_phys
           FROM cls
           LEFT JOIN (SELECT DISTINCT formulation_id FROM physicochemical_measurements) p
                  ON p.formulation_id = cls.formulation_id
           WHERE u=1 AND m=0 AND r=0""",
        con,
    )
    print("\nformulations whose only linked experiments are unlabeled:")
    print(q.to_string(index=False))

    # worst case: force every unlabeled-only formulation into the mRNA arm
    grp_a = cargo_groups(con, treat_unlabeled_as_mrna=False)
    grp_b = cargo_groups(con, treat_unlabeled_as_mrna=True)
    phys = phys_table(con)
    print(f"\ngrouping sizes  published: {grp_a.cargo.value_counts().to_dict()}"
          f"   unlabeled-as-mRNA: {grp_b.cargo.value_counts().to_dict()}")
    for col, (name, uselog) in MEASURES.items():
        da = prepare(phys.merge(grp_a, on="formulation_id"), col, uselog)
        db_ = prepare(phys.merge(grp_b, on="formulation_id"), col, uselog)
        print(f"\n-- {name}")
        print(line("published grouping", fit_re(da, uselog), uselog))
        print(line("unlabeled-only formulations called mRNA", fit_re(db_, uselog), uselog))
        print(f"   records added: {len(db_) - len(da)}")


# -------------------------------------------------------------------------- A4
def a4_duplicates(con):
    """Count what formulation_crossref actually flags, then resolve properly.

    The automatic rule that populates formulation_crossref matches on the
    ionizable lipid's InChIKey alone (the rows' own notes say so), so a
    "cluster" in that table is every formulation built on one ionizable lipid,
    not a set of duplicate recipes. Collapsing on it would destroy legitimately
    distinct formulations. The default resolution policy below therefore adds
    the conditions a duplicate recipe must also satisfy: the same lipid in each
    of the other three roles, and mol% ratios agreeing to within a tolerance.
    """
    TOL = 0.5          # mol% agreement required in every populated role
    AGGREGATORS = {"lnpdb", "lnp_ml", "lnp_atlas", "swisslipids",
                   "agile_candidates", "agile_finetune", "iphos_multiclass",
                   "iphos_targets"}

    xr = pd.read_sql(
        "SELECT formulation_id_a, formulation_id_b, match_confidence "
        "FROM formulation_crossref", con)
    print(f"\nflagged pairs in formulation_crossref: {len(xr)}")
    print(xr.match_confidence.value_counts().to_string())
    nodes = set(xr.formulation_id_a) | set(xr.formulation_id_b)
    print(f"distinct formulations in at least one flagged pair: {len(nodes)} "
          f"of {pd.read_sql('SELECT COUNT(*) n FROM formulations', con).n.iloc[0]}")

    def components(pairs, universe):
        parent = {n: n for n in universe}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for a, b in pairs:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[rb] = ra
        comps = defaultdict(list)
        for n in universe:
            comps[find(n)].append(n)
        return comps

    c_flag = components(zip(xr.formulation_id_a, xr.formulation_id_b), nodes)
    sz = pd.Series([len(v) for v in c_flag.values()])
    print(f"\nas flagged: {len(c_flag)} connected components, "
          f"median size {sz.median():.0f}, max {sz.max()}")
    print("  the largest components are single popular ionizable lipids, not "
          "duplicate recipes; this is why the flag is not a resolution.")

    # ---------------------------------------------------------- strict matching
    f = pd.read_sql(
        """SELECT fo.formulation_id, fo.source_dataset, fo.publication_id,
                  p.year AS pub_year,
                  li.inchi_key AS ion_key, lh.inchi_key AS help_key,
                  lp.inchi_key AS peg_key, ls.inchi_key AS sterol_key,
                  fo.ionizable_mol_pct, fo.helper_mol_pct,
                  fo.sterol_mol_pct, fo.peg_mol_pct,
                  CASE WHEN ph.formulation_id IS NOT NULL THEN 1 ELSE 0 END AS has_phys,
                  CASE WHEN ex.formulation_id IS NOT NULL THEN 1 ELSE 0 END AS has_exp
           FROM formulations fo
           LEFT JOIN publications p  ON p.publication_id = fo.publication_id
           LEFT JOIN lipids li ON li.lipid_id = fo.ionizable_lipid_id
           LEFT JOIN lipids lh ON lh.lipid_id = fo.helper_lipid_id
           LEFT JOIN lipids lp ON lp.lipid_id = fo.peg_lipid_id
           LEFT JOIN lipids ls ON ls.lipid_id = fo.sterol_lipid_id
           LEFT JOIN (SELECT DISTINCT formulation_id FROM physicochemical_measurements) ph
                  ON ph.formulation_id = fo.formulation_id
           LEFT JOIN (SELECT DISTINCT formulation_id FROM experiments) ex
                  ON ex.formulation_id = fo.formulation_id""",
        con,
    )
    print(f"\nformulations loaded: {len(f)}")

    # a strict key: all four lipid identities plus mol% rounded to the tolerance
    def molkey(v):
        return "NA" if pd.isna(v) else str(int(round(float(v) / TOL)))

    f["strict_key"] = (
        f.ion_key.fillna("NA") + "|" + f.help_key.fillna("NA") + "|"
        + f.peg_key.fillna("NA") + "|" + f.sterol_key.fillna("NA") + "|"
        + f.ionizable_mol_pct.map(molkey) + "|" + f.helper_mol_pct.map(molkey)
        + "|" + f.sterol_mol_pct.map(molkey) + "|" + f.peg_mol_pct.map(molkey))
    # a row with no identified ionizable lipid cannot be matched on composition
    matchable = f[f.ion_key.notna()].copy()
    print(f"  of which carry an identified ionizable lipid (matchable): "
          f"{len(matchable)}")

    g = matchable.groupby("strict_key")
    sizes = g.size()
    dup_keys = sizes[sizes > 1].index
    dup = matchable[matchable.strict_key.isin(dup_keys)]
    n_clusters = len(dup_keys)
    n_rows = len(dup)
    print(f"\nSTRICT DUPLICATE SETS (same lipid in all four roles and all four "
          f"mol% equal to within {TOL} mol%):")
    print(f"  duplicate sets:              {n_clusters}")
    print(f"  formulations inside them:    {n_rows}")
    print(f"  set size: median {sizes[sizes > 1].median():.0f}, "
          f"max {sizes.max()}")
    xsrc = dup.groupby("strict_key").source_dataset.nunique()
    print(f"  sets spanning >1 source:     {(xsrc > 1).sum()} "
          f"({100 * (xsrc > 1).mean():.1f}% of sets)")
    print(f"  sets inside a single source: {(xsrc == 1).sum()}")
    print("  largest contributing sources inside duplicate sets:")
    print(dup.source_dataset.value_counts().head(10).to_string())

    # how much of this the current flag already catches
    flagged_pairs = set()
    for a, b in zip(xr.formulation_id_a, xr.formulation_id_b):
        flagged_pairs.add((a, b))
        flagged_pairs.add((b, a))
    caught = uncaught = 0
    for _, mem in dup.groupby("strict_key"):
        ids = mem.formulation_id.tolist()
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                if (ids[i], ids[j]) in flagged_pairs:
                    caught += 1
                else:
                    uncaught += 1
    print(f"\n  strict duplicate pairs already flagged by formulation_crossref: "
          f"{caught}")
    print(f"  strict duplicate pairs the current flag misses:                 "
          f"{uncaught}")

    # --------------------------------------------- default resolution policy
    def rank(r):
        try:
            yr = int(r.pub_year)
        except (TypeError, ValueError):
            yr = 9999
        return (1 if r.source_dataset in AGGREGATORS else 0,
                -int(r.has_phys), -int(r.has_exp), yr, r.formulation_id)

    kept, removed = [], []
    for _, mem in dup.groupby("strict_key"):
        order = sorted(mem.itertuples(index=False), key=rank)
        kept.append(order[0].formulation_id)
        removed.extend(o.formulation_id for o in order[1:])
    n_form = len(f)
    print("\nDEFAULT RESOLUTION POLICY applied to the strict sets")
    print("  (keep one representative per set: primary-literature source over "
          "an aggregator, then a row carrying characterisation, then a row "
          "carrying experiments, then the earliest publication year):")
    print(f"  representatives kept:            {len(kept)}")
    print(f"  rows collapsed away:             {len(removed)}")
    print(f"  formulations in a resolved view: {n_form} - {len(removed)} = "
          f"{n_form - len(removed)}")
    tot_phys = int(dup.has_phys.sum())
    kept_phys = int(dup[dup.formulation_id.isin(kept)].has_phys.sum())
    print(f"  characterised rows inside duplicate sets: {tot_phys}; "
          f"retained by the policy: {kept_phys}")
    print("  source of the kept representative:")
    print(dup[dup.formulation_id.isin(kept)].source_dataset.value_counts()
          .head(12).to_string())

    # ------------------------------------------- effect on the published contrast
    grp = cargo_groups(con)
    phys = phys_table(con)
    removed_set = set(removed)
    for col, (name, uselog) in MEASURES.items():
        d = prepare(phys.merge(grp, on="formulation_id"), col, uselog)
        dres = d[~d.formulation_id.isin(removed_set)]
        print(f"\n-- {name}")
        print(line("unresolved (published)", fit_re(d, uselog), uselog))
        if dres.cargo.nunique() == 2 and dres.source_dataset.nunique() > 1:
            print(line("after default duplicate resolution", fit_re(dres, uselog), uselog))
            print(f"   records dropped by resolution: {len(d) - len(dres)}")
        else:
            print("   resolution leaves the model unidentified")


def a5_counts(con):
    print(f"\n{RULE}\nA5  COUNT RECONCILIATION\n{RULE}")

    print("\nraw lipid_class strings containing 'ionizable':")
    print(pd.read_sql(
        "SELECT lipid_class, COUNT(*) n FROM lipids "
        "WHERE lipid_class LIKE '%ionizable%' GROUP BY 1 ORDER BY n DESC", con
    ).to_string(index=False))

    print("\nionizable-lipid counts under the two definitions in the manuscript:")
    raw = pd.read_sql(
        "SELECT COUNT(*) n FROM lipids WHERE lipid_class='ionizable'", con).n.iloc[0]
    folded = pd.read_sql(
        "SELECT COUNT(*) n FROM lipids WHERE lipid_class LIKE 'ionizable%'", con).n.iloc[0]
    print(f"  exact string lipid_class='ionizable'            {raw}")
    print(f"  folding parenthetical qualifiers into 'ionizable' {folded}")
    print(f"  difference                                      {folded - raw}")

    print("\n3D-conformer coverage among ionizable lipids (folded definition):")
    print(pd.read_sql(
        """SELECT COUNT(*) AS n_ionizable,
                  SUM(CASE WHEN s.lipid_id IS NOT NULL THEN 1 ELSE 0 END) AS n_with_3d
           FROM lipids l
           LEFT JOIN (SELECT DISTINCT lipid_id FROM lipid_structure_files
                      WHERE lipid_id IS NOT NULL) s
                  ON s.lipid_id = l.lipid_id
           WHERE l.lipid_class LIKE 'ionizable%'""", con).to_string(index=False))

    print("\nlipids by folded class (parent label before any parenthesis):")
    lc = pd.read_sql(
        "SELECT COALESCE(lipid_class,'<NULL>') AS lipid_class, COUNT(*) n "
        "FROM lipids WHERE lipid_class IS NOT NULL AND lipid_class NOT LIKE 'SLM:%' "
        "GROUP BY 1", con)
    lc["parent"] = lc.lipid_class.str.replace(r"\s*\(.*\)", "", regex=True).str.strip()
    print(lc.groupby("parent").n.sum().sort_values(ascending=False).to_string())
    print(f"  sum over folded classes: {lc.n.sum()}")

    print("\nLNP-relevant lipids (linked to >=1 formulation in any role):")
    print(pd.read_sql(
        """SELECT COUNT(DISTINCT lipid_id) n FROM (
             SELECT ionizable_lipid_id AS lipid_id FROM formulations
             UNION SELECT helper_lipid_id FROM formulations
             UNION SELECT peg_lipid_id FROM formulations
             UNION SELECT sterol_lipid_id FROM formulations
             UNION SELECT fifth_component_lipid_id FROM formulations)
           WHERE lipid_id IS NOT NULL""", con).to_string(index=False))

    print("\nsource_datasets denominator:")
    contrib = pd.read_sql(
        """SELECT sd.dataset_id AS source_dataset,
                  (SELECT COUNT(*) FROM lipids       WHERE source_dataset=sd.dataset_id) AS lipids,
                  (SELECT COUNT(*) FROM formulations WHERE source_dataset=sd.dataset_id) AS formulations,
                  (SELECT COUNT(*) FROM physicochemical_measurements WHERE source_dataset=sd.dataset_id) AS phys,
                  (SELECT COUNT(*) FROM experiments  WHERE source_dataset=sd.dataset_id) AS experiments
           FROM source_datasets sd""",
        con,
    )
    contrib["total"] = contrib[["lipids", "formulations", "phys", "experiments"]].sum(axis=1)
    print(f"  registered source_datasets rows: {len(contrib)}")
    empty = contrib[contrib.total == 0]
    print(f"  registered sources contributing zero rows to every table: {len(empty)}")
    print(empty.to_string(index=False))
    print(f"  registered sources contributing at least one row: {len(contrib) - len(empty)}")
    print("\n  sources contributing at least one FORMULATION: "
          f"{(contrib.formulations > 0).sum()}")
    print("  sources contributing at least one EXPERIMENT:   "
          f"{(contrib.experiments > 0).sum()}")
    print("  sources contributing at least one PHYS record: "
          f"{(contrib.phys > 0).sum()}")

    print("\nfifth-component usage (bears on the single-slot schema limitation):")
    print(pd.read_sql(
        """SELECT COUNT(*) AS n_with_fifth_lipid,
                  (SELECT COUNT(*) FROM formulations WHERE fifth_component_mol_pct IS NOT NULL)
                    AS n_with_fifth_molpct
           FROM formulations WHERE fifth_component_lipid_id IS NOT NULL""",
        con).to_string(index=False))
    print(pd.read_sql(
        """SELECT source_dataset, COUNT(*) n FROM formulations
           WHERE fifth_component_lipid_id IS NOT NULL
           GROUP BY 1 ORDER BY n DESC""", con).to_string(index=False))
    print("\nformulations with all five lipid slots filled:")
    print(pd.read_sql(
        """SELECT COUNT(*) n FROM formulations
           WHERE ionizable_lipid_id IS NOT NULL AND helper_lipid_id IS NOT NULL
             AND peg_lipid_id IS NOT NULL AND sterol_lipid_id IS NOT NULL
             AND fifth_component_lipid_id IS NOT NULL""", con).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db_path")
    ap.add_argument("--only", nargs="*", default=None,
                    help="subset of a1 a2 a3 a4 a5")
    args = ap.parse_args()
    con = ro(args.db_path)
    todo = {"a1": a1_joint_model, "a2": a2_characterisation_complete,
            "a3": a3_unlabeled, "a4": a4_duplicates, "a5": a5_counts}
    for k, fn in todo.items():
        if args.only and k not in args.only:
            continue
        fn(con)
    con.close()


if __name__ == "__main__":
    sys.exit(main())
