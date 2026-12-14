# Phase 0 freeze record

Everything downstream is evaluated against these splits. A split redefined after
seeing model results is not a split, so this file records exactly what was frozen.

| | |
|---|---|
| Frozen | 2026-10-13 |
| Database | `/scratch/em3g20/lnp_data/lnp_phase0.db` |
| SHA-256 | `26a147698bf3343b534ac71304eb451f7339391181357d884ea7a9465cb02dd4` |
| Source database | `/scratch/em3g20/lnp_data/lnp.db` (untouched) |
| Source SHA-256 | `e0333bcf9e2caf8e84c10be505405561833f6a610790c2e8a899fe5ad808860d` |
| Split seed | `20260928` |
| RDKit | 2025.09.6 (`/home/em3g20/.conda/envs/lsd`) |
| Python | 3.11.16 |

## Frozen contents

| Object | Rows |
|---|---|
| `experiment_standardised` | 35,987 |
| `benchmark_splits` | 63,314 |
| `reference_lipids` | 15 |
| `endpoint_ontology` | 689 (400 classified) |
| `excluded_lipids` | 25 |
| `lipid_corrections` | 2 |

## Split tasks

- `loso_publication` — 46 folds, one per study. Tests generalisation to a **new
  study**; anchor lipids deliberately cross the boundary, which is the mechanism
  that connects the scales, not a leak.
- `grouped_chem` — train/val/test on disjoint `chem_id` sets (9,313 / 1,996 /
  1,995). Tests generalisation to a **new molecule**. Verified: no `chem_id`
  appears in more than one split.

Paper 1's leakage demonstration needs both, plus a random split as the inflated
baseline.

## Verifying

```bash
sha256sum /scratch/em3g20/lnp_data/lnp_phase0.db   # must match above
```

If it does not match, the database has changed since freezing and any result
quoted against these splits must be re-derived.

## Promotion decision

`lnp_phase0.db` is kept SEPARATE from `lnp.db`, deliberately.

`lnp.db` remains the frozen artefact behind the published dataset paper, so its
numbers keep reproducing from an untouched file. `lnp_phase0.db` is the
modelling substrate. Phase 0 is additive, so nothing is lost by the separation,
and the dataset paper's provenance stays clean.

Promote only if a single database is needed for a public release, and tag a
snapshot of `lnp.db` first.

## Anchor policy

Two levels, recorded per row in `experiment_standardised.anchor_kind`:

- `benchmark` — one of the 15 CAS-verified reference lipids. Preferred wherever
  present, because "4x better than MC3" is interpretable.
- `recurrent` — any lipid appearing in at least 3 assay blocks. Equating needs
  the same structure in two blocks, not a famous one.

Restricting to benchmarks alone left tier A at 29.5% of experiments. The
two-level scheme gives 76.7%. The weaker kind is flagged rather than hidden: a
combinatorial library member recurs because one aggregator reused a library, not
because the field adopted it, and results should be reported by anchor kind.
