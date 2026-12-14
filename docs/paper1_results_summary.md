# Paper 1 — results summary

Every number below is reproducible from a frozen database and a recorded seed.
Database SHA-256 in `phase0/FREEZE.md`; split seed `20260928`; environment
`/scratch/em3g20/.conda/envs/lnpbench`. The loader refuses to run if the
database no longer matches.

Unless stated otherwise, results are for **reporter-luminescence endpoints**:
24,545 experiments, 55 blocks, 12,358 lipids, 36 publications. That is 76% of
the modellable set, and reporting it separately is what keeps the claim honest —
this is a benchmark for reporter-based delivery prediction, not for delivery in
general.

## The four findings

### 1. Performance collapses when the split respects study structure

| Split | Gradient boosting | Ridge |
|---|---|---|
| Random | 0.693 | 0.405 |
| Grouped by chemistry | 0.556 | 0.378 |
| Leave one study out | **0.261** | **0.223** |

Within-block Spearman. Random to leave-one-study-out is a 62% drop for gradient
boosting. Both model classes show the same ordering, so the result is about the
data rather than an architecture.

Scrambled-label controls: −0.004, +0.039, +0.052. Nothing leaks through the
features, so the rest of the numbers are interpretable.

### 2. Connectivity is the mechanism

How much chemistry a held-out study shares with training predicts how well the
model does on it:

```
Spearman(fold rho, fraction of lipids shared) = +0.890   (34 folds)
Spearman(fold rho, fraction of rows shared)   = +0.891
```

Studies sharing no chemistry with training score **at or below zero**; studies
sharing all of it score 0.6 to 0.9. The model is not learning transferable
structure–activity, it is recognising molecules it has already seen.

Ten of 34 folds score below zero. Per-fold values run from −0.41 to +0.90, so a
pooled number would have reported about 0.8 and been badly wrong.

### 3. Chemistry carries it; formulation adds nothing

Paired on folds both configurations scored:

| Removed | Paired folds | Full | Ablated | Drop |
|---|---|---|---|---|
| Formulation | 34 | 0.261 | 0.294 | **+0.001** |
| Structure | 14 | 0.353 | 0.212 | **+0.164** |
| Structure (keeping context) | 15 | 0.458 | 0.213 | **+0.136** |

Dropping formulation entirely costs nothing — full is better in 18 of 34 folds,
a coin flip. Dropping structure costs 0.14 to 0.16.

Pairing matters here. Formulation-only scores far fewer folds, because its nine
features barely vary within a block and predictions go near-constant, leaving
Spearman undefined. The folds it *can* score are the easier ones, so the
marginal comparison understates the structure effect.

### 4. The result is not an artefact of the blocking

| Block definition | Blocks | Grouped | Leave-one-study-out | Gap |
|---|---|---|---|---|
| Publication only | 32 / 34 | 0.594 | 0.227 | +0.367 |
| + endpoint | 35 / 39 | 0.604 | 0.223 | +0.381 |
| **+ model + cargo (used)** | 44 / 52 | 0.556 | 0.261 | **+0.295** |
| + delivery target | 47 / 57 | 0.586 | 0.213 | +0.373 |
| + dose | 47 / 57 | 0.586 | 0.213 | +0.373 |

Granularity varies by 78% and the gap stays between +0.295 and +0.381. The
definition actually used gives the **smallest** gap of the five, so the headline
is not flattered by that choice — four alternatives would strengthen it.

Adding dose on top of delivery target changes nothing, so the partition has
saturated: there is no finer meaningful blocking in this data.

## Taken together

The model learns chemistry, not formulation. But what it learns is
**molecule-specific recognition rather than transferable structure–activity**,
which is why performance tracks how much of the test chemistry it has already
seen and collapses to zero when it has seen none.

That is a more precise claim than "study effects dominate", and better
supported: it rests on three independent routes — the split comparison, the
connectivity correlation, and the feature ablation.

## Why cross-study comparison is hard here

- **269 of 273** mRNA endpoint names (98.5%) appear in exactly one publication.
- Even within the single harmonised endpoint spanning 31 publications, the
  largest connected component covers 36.6% of experiments at one shared lipid,
  falling to **18.8%** at two.
- Across tier A+B, requiring two shared lipids leaves the largest component
  covering **29.6%** of experiments.

A shared endpoint name does not imply comparability.

## Anchor policy

Anchors are two-level, recorded per row in `anchor_kind`:

- **`benchmark`** — one of 15 CAS-verified reference lipids. Preferred wherever
  present, because "4x better than MC3" is interpretable.
- **`recurrent`** — any lipid appearing in at least three assay blocks.

Equating needs the same structure in two blocks, not a famous one. Restricting
to benchmarks alone left tier A at 29.5% of experiments; the two-level rule
gives **76.7%**, and empties tier C entirely.

| Anchor kind | Experiments | Blocks | With `anchor_relative` |
|---|---|---|---|
| benchmark | 9,325 | 28 | 74.1% |
| recurrent | 18,287 | 60 | 83.4% |

The weaker kind is flagged rather than hidden. A combinatorial library member
recurs because one aggregator reused a library, not because the field
independently adopted it, so results should be read by anchor kind.

## Secondary results, with their limits stated

**The two response variables are the same ordering.** `rank_pct_in_block`,
`z_in_block` and `anchor_relative` correlate at ρ = 1.0000 within every block,
because each is a monotone transform of the same direction-adjusted value. They
are one construction in three costumes, so no choice among them answers a
reviewer's objection that the response is constructed. Varying the *blocking*
does, which is why that analysis exists.

**Anchor choice moves magnitude but never ordering.** Across the six tier-A
blocks holding more than one reference lipid and at least ten rows, re-anchoring
leaves ρ = 1.0000 every time, while the median relative value shifts by up to
3.6 log2 units. Rank-based conclusions are invariant; the variance decomposition
is not, and its numbers should be read as conditional on the anchor preference.

**Variance decomposition: both bases estimable, and they disagree.** After
broadening the anchor rule, `log2_ratio` spans 46 blocks and `log_difference`
37, so neither is dismissible as too thin:

| | `log2_ratio` | `log_difference` |
|---|---|---|
| | 3,490 rows, 46 blocks, 1,986 lipids | 18,665 rows, 37 blocks, 7,242 lipids |
| block | 49.5% | 35.7% |
| chemistry | 7.3% | 40.0% |
| residual | 43.1% | 24.3% |

Block dominates under one basis, chemistry under the other. Both are reported;
neither is averaged into the other. The feature ablation is the tiebreaker, and
it finds chemistry much the stronger term.


## Statistical basis, and what it can and cannot detect

**The unit of replication is the held-out study, not the row.** Every claim
below rests on 34 studies and 98 assay blocks. The 24,545-row count is not the
sample size and should not be quoted as though it were.

**Almost nothing is excluded by the fold filter.** Of 37 leave-one-study-out
folds in the luminescence set, 34 are scored and 3 are dropped as too small
(`pub_299`, 24 rows / 2 lipids; `pub_7`, 10 rows; `pub_405`, 4 rows) — together
38 experiments, **0.15% of the data**. Across all endpoint classes the figure is
8 of 47 folds and 0.41% of rows. The dropped folds are small, not a systematic
class.

**The conclusion does not depend on where that threshold falls** (Figure S3):

| Minimum fold size | Folds scored | Median ρ |
|---|---|---|
| no filter | 34 | +0.261 |
| 30 rows, 8 lipids (used) | 34 | +0.261 |
| 100 rows, 20 lipids | 27 | +0.276 |
| 200 rows, 40 lipids | 20 | +0.247 |

Raising the threshold until 40% of folds are discarded moves the median only
between +0.247 and +0.276. The interquartile range tightens as the threshold
rises, so small folds add noise but no bias.

**Interval and power, bootstrapped over folds.** Resampling studies rather than
rows, because rows within a study are not independent:

```
folds n = 34    mean ρ = +0.324    median ρ = +0.261
95% CI on the mean: [+0.190, +0.460]
P(mean ρ > 0) = 1.0000
```

Fold-level standard deviation is 0.408, giving a standard error of 0.070 at
n = 34. A difference of about **0.20 in mean ρ is detectable at 80% power**.

That bounds what this benchmark can support. The leakage gap — 0.693 under a
random split against 0.261 under leave-one-study-out, a difference of 0.43 — is
comfortably inside that range. A subtler comparison, such as two model
architectures differing by 0.1, is **not** detectable with 34 folds and should
not be claimed from this data.

## Known limitations

- **76% of the modellable set is luminescence.** Claims are scoped to
  reporter-based delivery.
- **The real sample size is 98 blocks and 34 folds**, not 31,663 rows. Every
  claim should be phrased against those counts.
- **Tier C is now empty** — under the two-level anchor rule every block with
  two or more lipids has an anchor.
- **Library difficulty is untested.** `source_datasets` has no library-size or
  design field, so the tier-B assumption that blocks screened comparably
  difficult libraries remains an assumption.
- **Pretrained published models are not evaluated.** AGILE trained on blocks
  that are inside this benchmark, and LipoBART on iPhos, which is also inside
  it. Any evaluation of their released weights would be contaminated in a way
  that cannot be verified from the outside.

## Artefacts

| Path | Contents |
|---|---|
| `figures/paper1/` | Figures 1–5, S1–S3 |
| `results/paper1_tables/` | Tables 1–5, S1, as CSV and LaTeX |
| `results/task_1_2/` | Connectivity analysis |
| `results/task_1_3/` | Anchor sensitivity |
| `results/blocking_*.csv` | Block-definition sensitivity |
| `lnp_bench/` | The harness |
| `phase0/FREEZE.md` | Database hash, seed, environment |
