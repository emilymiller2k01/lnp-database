"""
run.py -- wire the four modules into one experiment, and the smoke test.

A single experiment is (data subset, feature config, model, split). Everything
in Paper 1 is a loop over those four. Keeping the wiring here means data.py,
features.py, models.py and evaluate.py never import each other.

USAGE
    python -m lnp_bench.run --smoke
    python -m lnp_bench.run --endpoint reporter_luminescence --model gbm --split loso_publication
    python -m lnp_bench.run --endpoint reporter_luminescence --model gbm --split random --scramble
"""

from __future__ import annotations

import argparse
import json
import sys
import time

import pandas as pd

from . import data, evaluate, features, models


def experiment(endpoint_classes=None, preset="full", model_name="gbm",
               task="loso_publication", response="rank_pct_in_block",
               tiers=("A", "B"), scramble=False, db_path=data.DEFAULT_DB,
               blocking=None, representation=None, verbose=True) -> dict:
    """One experiment. `representation`, if given, replaces `preset`: the
    presets vary WHICH feature blocks are present (the ablation), the
    representations vary how the structure block is ENCODED (the sweep)."""
    frozen = data.verify(db_path)
    df = data.load(db_path=db_path, tiers=tiers, response=response,
                   endpoint_classes=endpoint_classes)
    if blocking and blocking != "current":
        # re-blocking rebuilds the response, so it must happen BEFORE
        # scrambling, which shuffles within whatever blocks then exist
        df = data.reblock(df, blocking)
    if scramble:
        df = evaluate.scramble_within_block(df, seed=frozen.seed)

    cfg = (features.representation(representation) if representation
           else features.PRESETS[preset])
    splits = data.load_splits(db_path, task="grouped_chem" if task == "random" else task)

    if verbose:
        print(data.describe(df))
        print(f"features          {representation or preset} ({cfg.label()})")
        print(f"model             {model_name}")
        print(f"blocking          {blocking or 'current'}")
        print(f"split             {task}{'  [SCRAMBLED CONTROL]' if scramble else ''}")
        print()

    results, blocks, t0 = [], [], time.time()
    for fold, train, test in evaluate.iter_folds(df, splits, task, seed=frozen.seed):
        # categories AND imputation medians come from TRAIN only
        fitted = features.fit(train, cfg)
        Xtr, names = features.build(train, cfg, fitted)
        Xte, _ = features.build(test, cfg, fitted)
        assert Xtr.shape[1] == Xte.shape[1], (
            f'feature width mismatch in fold {fold}: '
            f'train={Xtr.shape[1]} test={Xte.shape[1]}')
        m = models.build(model_name)
        # nn1 needs to know which columns are fingerprint bits; every other
        # model class treats X as an undifferentiated matrix and has no hook
        if hasattr(m, "set_feature_names"):
            m.set_feature_names(names)
        # a graph model reads the molecule rather than the matrix, so it is
        # handed the fold's SMILES immediately before each call
        if hasattr(m, "set_molecules"):
            m.set_molecules(train.canonical_smiles.to_numpy())
        m = m.fit(Xtr, train.y.to_numpy())
        if hasattr(m, "set_molecules"):
            m.set_molecules(test.canonical_smiles.to_numpy())
        results.append(evaluate.score_fold(test, m.predict(Xte), fold,
                                           block_sink=blocks))
        if verbose:
            r = results[-1]
            print(f"  fold {str(fold)[:26]:28s} n={r.n_test:6d} "
                  f"blocks={r.n_blocks:3d} rho_med={r.spearman_median_block:+.3f}")

    summary = evaluate.summarise(results, seed=frozen.seed)
    summary.update(endpoint=endpoint_classes, preset=preset, model=model_name,
                   representation=representation or cfg.representation,
                   blocking=blocking or "current",
                   split=task, response=response, scrambled=scramble,
                   seconds=round(time.time() - t0, 1), db_sha256=frozen.db_sha256)
    if verbose:
        print()
        print(json.dumps({k: v for k, v in summary.items() if k != "db_sha256"},
                         indent=2, default=str))
    return {"summary": summary, "folds": evaluate.results_frame(results),
            "blocks": pd.DataFrame(blocks)}


def smoke() -> int:
    """Fast end-to-end check. Run before every real experiment."""
    print("=== lnp_bench smoke test ===\n")
    ok = True

    frozen = data.verify()
    print(f"[ok] hash guard         {frozen.db_sha256[:16]}...  seed={frozen.seed}")

    df = data.load(endpoint_classes=("reporter_luminescence",))
    assert len(df) > 20000 and df.block_id.nunique() > 40
    print(f"[ok] loader             {len(df):,} rows, {df.block_id.nunique()} blocks")

    X, names = features.build(df.head(500), features.PRESETS["full"])
    assert X.shape[0] == 500 and len(names) == X.shape[1]
    print(f"[ok] features           {X.shape}")

    # Metric sanity, checked directly rather than inferred. A constant
    # prediction gives NaN under Spearman, so the mean baseline cannot test
    # this -- an earlier version of this smoke test passed vacuously for
    # exactly that reason.
    import numpy as np
    perfect = evaluate.spearman(np.arange(50.0), np.arange(50.0))
    reversed_ = evaluate.spearman(np.arange(50.0), -np.arange(50.0))
    if not (abs(perfect - 1.0) < 1e-9 and abs(reversed_ + 1.0) < 1e-9):
        print(f"[FAIL] spearman wrong: perfect={perfect}, reversed={reversed_}")
        ok = False
    else:
        print(f"[ok] spearman            perfect=+1.000 reversed=-1.000")

    # A noise baseline must score ~0 while exercising the full ranking path.
    splits = data.load_splits(task="grouped_chem")
    folds = list(evaluate.iter_folds(df, splits, "grouped_chem"))
    assert folds, "no folds produced"
    fold, train, test = folds[0]
    Xte, _ = features.build(test, features.PRESETS["full"])
    res = evaluate.score_fold(test, models.build("random").predict(Xte), fold)
    if np.isnan(res.spearman_median_block):
        print("[FAIL] random baseline scored NaN -- metric is not exercised")
        ok = False
    elif abs(res.spearman_median_block) > 0.08:
        print(f"[FAIL] random baseline scored rho={res.spearman_median_block:+.3f}, "
              f"expected ~0 -- metric is inventing skill")
        ok = False
    else:
        print(f"[ok] random baseline     rho={res.spearman_median_block:+.3f} "
              f"over {res.n_blocks} blocks (expected ~0)")

    s = evaluate.summarise([res])
    assert "n_folds" in s
    print(f"[ok] summarise          {s['n_folds']} fold(s)")

    print("\n" + ("all checks passed" if ok else "FAILURES -- do not run experiments"))
    return 0 if ok else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--endpoint", default=None)
    ap.add_argument("--preset", default="full", choices=sorted(features.PRESETS))
    ap.add_argument("--model", default="gbm", choices=sorted(models.REGISTRY))
    ap.add_argument("--split", default="loso_publication",
                    choices=["random", "grouped_chem", "loso_publication"])
    ap.add_argument("--response", default="rank_pct_in_block", choices=data.RESPONSES)
    ap.add_argument("--tiers", default="AB")
    ap.add_argument("--scramble", action="store_true")
    ap.add_argument("--representation", default=None,
                    choices=sorted(features.REPRESENTATIONS),
                    help="encode the structure block this way instead of "
                         "using --preset (representation sweep)")
    ap.add_argument("--blocking", default=None,
                    choices=sorted(data.BLOCK_DEFINITIONS),
                    help="alternative block definition (sensitivity analysis)")
    ap.add_argument("--out", default=None, help="write per-fold results to this CSV")
    a = ap.parse_args(argv)

    if a.smoke:
        return smoke()

    out = experiment(
        endpoint_classes=(a.endpoint,) if a.endpoint else None,
        preset=a.preset, model_name=a.model, task=a.split,
        response=a.response, tiers=tuple(a.tiers), scramble=a.scramble,
        blocking=a.blocking, representation=a.representation)
    if a.out:
        out["folds"].to_csv(a.out, index=False)
        # per-block detail: the only source of spread for the single-fold splits
        block_path = a.out.replace(".csv", "_blocks.csv")
        out["blocks"].to_csv(block_path, index=False)
        print(f"\nwrote {a.out}")
        print(f"wrote {block_path}  ({len(out['blocks'])} blocks)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
