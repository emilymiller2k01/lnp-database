"""Where do exact fingerprint matches between train and test come from?

The neighbour-similarity diagnostic reports that a large share of test rows
have a training structure at Tanimoto 1.0. Under a random split that is
expected and is the point. Under the chemistry-grouped split it is not: that
split partitions chem_id, so no structure should appear on both sides.

Two explanations have opposite consequences and must be told apart:

  (a) the split leaks  -- a chem_id really is in both folds, which would be a
      defect in the frozen split and would invalidate the grouped-split row;
  (b) the representation cannot separate them -- two DISTINCT chem_ids carry
      identical Morgan bits. Section 2.1.1 keeps genuine stereoisomer pairs as
      separate entities deliberately, and Morgan fingerprints computed without
      chirality fold them back together. The split is then correct and the
      FEATURES are the leak.

(a) is checked directly against the split. (b) is checked by comparing the
14-character InChIKey skeletons of the colliding pair: equal skeletons with
unequal full keys is a stereoisomer or tautomer pair, which is case (b).

Also reports, per leave-one-study-out fold, nearest-neighbour similarity
against that fold's gradient-boosting score -- the representation-level
counterpart of the chem_id overlap in Section 3.4.

    $PY -m analysis.task_1_5_exact_match_audit
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from lnp_bench import data, evaluate, features

ENDPOINT = "reporter_luminescence"


def fingerprint_keys(frame: pd.DataFrame, cfg, fitted) -> np.ndarray:
    """One packed fingerprint per row of `frame`, in row order."""
    X, names = features.build(frame, cfg, fitted)
    fp = np.array([i for i, n in enumerate(names) if n.startswith("fp_")])
    return np.packbits(X[:, fp] > 0, axis=1)


def audit_grouped_split() -> None:
    frozen = data.verify()
    df = data.load(tiers=("A", "B"), response="rank_pct_in_block",
                   endpoint_classes=(ENDPOINT,))
    splits = data.load_splits(data.DEFAULT_DB, task="grouped_chem")
    _, train, test = next(iter(evaluate.iter_folds(df, splits, "grouped_chem",
                                                   seed=frozen.seed)))
    print(f"grouped_chem: train {len(train):,} rows / {train.chem_id.nunique()} "
          f"chem_id, test {len(test):,} rows / {test.chem_id.nunique()} chem_id")

    shared = set(train.chem_id) & set(test.chem_id)
    print(f"(a) chem_id present on BOTH sides: {len(shared)}"
          f"   <- non-zero would mean the frozen split leaks")

    cfg = features.PRESETS["full"]
    fitted = features.fit(train, cfg)
    tr = train.drop_duplicates("chem_id").reset_index(drop=True)
    te = test.drop_duplicates("chem_id").reset_index(drop=True)
    ktr, kte = fingerprint_keys(tr, cfg, fitted), fingerprint_keys(te, cfg, fitted)
    lookup = {k.tobytes(): i for i, k in enumerate(ktr)}

    hits = [(j, lookup[k.tobytes()]) for j, k in enumerate(kte)
            if k.tobytes() in lookup]
    print(f"(b) test structures whose Morgan bits exactly match a training "
          f"structure: {len(hits)} of {len(te)} ({len(hits) / len(te):.1%})")

    same_smiles = sum(1 for j, i in hits
                      if te.canonical_smiles[j] == tr.canonical_smiles[i])
    diff = [(j, i) for j, i in hits
            if te.canonical_smiles[j] != tr.canonical_smiles[i]]
    print(f"    identical canonical SMILES under two chem_id: {same_smiles}")
    print(f"    different SMILES, identical fingerprint:      {len(diff)}")

    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    stereo, homologue, mw_gap, atom_gap = 0, 0, [], []
    for j, i in diff:
        m1 = Chem.MolFromSmiles(te.canonical_smiles[j])
        m2 = Chem.MolFromSmiles(tr.canonical_smiles[i])
        if not (m1 and m2):
            continue
        if Chem.MolToInchiKey(m1)[:14] == Chem.MolToInchiKey(m2)[:14]:
            stereo += 1
            continue
        d_atoms = m1.GetNumHeavyAtoms() - m2.GetNumHeavyAtoms()
        atom_gap.append(d_atoms)
        mw_gap.append(rdMolDescriptors.CalcExactMolWt(m1)
                      - rdMolDescriptors.CalcExactMolWt(m2))
        # a homologue differs by whole CH2 units and nothing else: same count of
        # every element except carbon and hydrogen
        f1 = rdMolDescriptors.CalcMolFormula(m1)
        f2 = rdMolDescriptors.CalcMolFormula(m2)
        strip = lambda f: "".join(ch for ch in f if not ch.isdigit())
        if strip(f1) == strip(f2) and d_atoms != 0:
            homologue += 1

    print(f"    of those, same InChIKey skeleton (stereoisomer/tautomer): "
          f"{stereo} of {len(diff)}")
    print(f"    DIFFERENT molecules with identical fingerprints: "
          f"{len(diff) - stereo}")
    if atom_gap:
        a = np.abs(np.array(atom_gap)); w = np.abs(np.array(mw_gap))
        print(f"      same elemental composition, differing count "
              f"(chain-length homologues): {homologue}")
        print(f"      heavy-atom difference: median {np.median(a):.0f}, "
              f"max {a.max():.0f}, zero in {(a == 0).sum()} cases")
        print(f"      molecular-weight difference: median {np.median(w):.1f}, "
              f"max {w.max():.1f} Da")
        print(f"      NOTE: Morgan r=2 BINARY bits record which radius-2"
              f" environments occur,")
        print(f"      not how many, so a longer and a shorter aliphatic tail set"
              f" the same bits.")
    for j, i in diff[:4]:
        print(f"      test  {te.chem_id[j]}: {te.canonical_smiles[j][:88]}")
        print(f"      train {tr.chem_id[i]}: {tr.canonical_smiles[i][:88]}")


def per_fold_loso(outdir: str = "results") -> None:
    sim = pd.read_csv(f"{outdir}/nn_similarity_rows_{ENDPOINT}.csv")
    sim = sim[sim.split == "loso_publication"]
    per_fold = sim.groupby("fold").agg(
        frac_rows_exact=("max_tanimoto", lambda s: float((s >= 1.0).mean())),
        median_sim=("max_tanimoto", "median"))
    blocks = pd.read_csv(
        f"{outdir}/reporter_luminescence_gbm_loso_publication_full_blocks.csv")
    score = blocks.dropna(subset=["spearman"]).groupby("fold").spearman.median()
    j = per_fold.join(score.rename("gbm_rho"), how="inner").dropna()
    print(f"\nper-fold, leave one study out (n = {len(j)}):")
    for col, label in [("frac_rows_exact", "fraction of rows with an exact match"),
                       ("median_sim", "median nearest-neighbour Tanimoto")]:
        rho = evaluate.spearman(j[col].to_numpy(), j.gbm_rho.to_numpy())
        print(f"    gbm rho vs {label:38s} rho = {rho:+.3f}")
    j.to_csv(f"{outdir}/nn_similarity_per_fold_loso.csv")
    print(f"    wrote {outdir}/nn_similarity_per_fold_loso.csv")


if __name__ == "__main__":
    audit_grouped_split()
    per_fold_loso()
