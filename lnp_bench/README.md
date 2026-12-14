# lnp_bench — Paper 1 evaluation harness

Task 1.0 of the Paper 1 work plan. Built once, used by every experiment in
Papers 1–4.

## Environment

```bash
PY=/scratch/em3g20/.conda/envs/lnpbench/bin/python
```

Created with conda-forge: python 3.11, rdkit 2025.09.6, scikit-learn 1.9.1,
lightgbm 4.7.0, scipy, statsmodels 0.15.0, pandas, numpy, matplotlib, pytest.

The older `lsd` env has RDKit but no sklearn/lightgbm, so it runs the loader,
features and metrics but not the real models. Use `lnpbench` for anything whose
number reaches the paper.

## Quick start

```bash
$PY -m lnp_bench.run --smoke                       # always, before anything else
$PY -m lnp_bench.run --endpoint reporter_luminescence --model gbm --split loso_publication
$PY -m lnp_bench.run --endpoint reporter_luminescence --model gbm --split random --scramble
```

## Modules

| Module | Responsibility |
|---|---|
| `data.py` | load the frozen modellable set; **refuses to run on a changed database** |
| `features.py` | three independently switchable feature blocks, and the representation sweep |
| `physchem.py` | explicit physical parameterisation of a lipid (tails, packing, basicity) |
| `models.py` | model classes behind one interface |
| `dmpnn.py` | directed message passing over the molecular graph (needs torch) |
| `evaluate.py` | split protocol and metrics |
| `run.py` | wiring + smoke test |

The four never import each other; `run.py` does the wiring. Adding a model or a
feature block touches one file.

## Representations (added in revision)

`--preset` varies WHICH feature blocks are present; `--representation` varies
how the structure block is ENCODED. The second exists because Section 3.5 of
the paper shows that binary Morgan r=2 cannot separate chain-length
homologues and predicts that counts or a wider radius would, without testing
it.

```bash
$PY -m lnp_bench.run --endpoint reporter_luminescence --model gbm \
    --split grouped_chem --representation morgan_r2_count_2048
$PY -m analysis.task_2_1_representation_collisions   # what each one still collides
$PY -m analysis.task_2_2_representation_scores       # what each one scores
```

Available: `morgan_r2_bin_2048` (the paper's), `morgan_r2_count_2048`,
`morgan_r3_count_2048`, `morgan_r4_count_4096`, `physchem`,
`morgan_r2_count_physchem`, `graph`.

## The graph model needs a second environment

```bash
GPY=/home/em3g20/envs/lnpgnn/bin/python     # the lnpbench env + torch 2.5.1
$GPY -m analysis.task_2_4_dmpnn_check       # always, before spending folds
$GPY -m lnp_bench.run --model dmpnn --representation graph --split loso_publication
```

torch is deliberately NOT added to `lnpbench`: every number in the paper except
the graph rows was computed in that environment and should keep deriving from
it. `lnpgnn` is a venv created with `--system-site-packages` over `lnpbench`,
so it inherits rdkit, sklearn and lightgbm unchanged and adds only torch.

`dmpnn.py` is the Chemprop D-MPNN reimplemented in plain torch rather than the
package, which would pull in Lightning and its own CLI. Because a graph model
fails silently when its indices are wrong, `task_2_4_dmpnn_check` verifies the
reverse-bond bookkeeping, that homologues get distinct untrained embeddings,
that it can recover a synthetic chain-length target, and that it is
deterministic. `submit_dmpnn.sh` refuses to run folds if that check fails.

## Three design decisions worth knowing

**The hash guard is not optional.** Phase 0 was rebuilt a dozen times and its
hash changed each time. Fitting against a drifted database produces no visible
symptom — the code runs, the metrics compute, the numbers are irreproducible.
`data.verify()` runs on every load. `skip_hash_check=True` exists for
development only and must never produce a number for the paper.

**Within-block Spearman is the primary metric.** The response is a rank *within
a block*; correlating across blocks asks the model to order lipids that were
never measured against each other, which is the question the paper says is
unanswerable. So: correlate inside each block, then aggregate — reporting both
the median across blocks and the size-weighted mean. When they disagree, one
large block is carrying the result, which is worth seeing rather than averaging
away.

**The context block is off by default.** `model_type_clean` +
`delivery_target_clean` + `cargo_class` may jointly identify a block almost
uniquely, letting a model learn the block mean and ignore chemistry. That scores
well and means nothing. Turn it on knowingly, and run `--scramble` first.

## Feature presets

| Preset | Blocks | Used for |
|---|---|---|
| `full` | structure + formulation | the default for Task 1.1 |
| `structure_only` | structure | Task 1.4 ablation |
| `formulation_only` | formulation | Task 1.4 ablation |
| `structure_free` | formulation + context | Task 1.1's structure-free baseline |
| `with_context` | all three | leakage probe — expect inflation |

## A note on the smoke test

Its first version passed vacuously. It used the mean baseline to check the rank
metric, but a constant prediction has zero variance so Spearman returns NaN —
the test reported "ok" having validated nothing. It now checks `spearman()`
directly against known inputs (+1 and −1) and uses a *noise* baseline, which
exercises the full ranking path and must score ≈0.

If the random baseline ever scores materially above zero, stop: the metric is
inventing skill and no other number can be trusted.

## Status

- [x] `data.py` — loader with hash guard, verified to refuse a mismatched hash
- [x] `features.py` — three blocks, five presets
- [x] `models.py` — mean, random, ridge, GBM (LightGBM with sklearn fallback)
- [x] `evaluate.py` — three splits, within-block metrics, scrambled-label control, fold-level bootstrap
- [x] `run.py` + smoke test
- [ ] GNN — stubbed deliberately; add after Task 1.1's first luminescence run,
      since gbm and linear already support the headline claim and torch is a
      heavy dependency to take on before knowing whether it holds
