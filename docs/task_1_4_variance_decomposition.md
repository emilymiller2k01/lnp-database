# Task 1.4 (reworked): variance decomposition on `anchor_relative`

Supersedes the Task 1.4 section of the Paper 1 work plan. The change: the
response is `anchor_relative`, not `rank_pct_in_block`.

## Why the response changed

A within-block rank cannot support a variance decomposition. The question is
"how much of delivery variance is chemistry, how much is formulation, how much
is the study" — but ranks are *defined* within a block, so the between-block
term has been normalised away before the model sees it. Partitioning variance on
`rank_pct` would estimate the study effect as approximately zero by
construction, which is an artefact, not a finding.

`anchor_relative` is the only response here that carries a cross-block
magnitude. "4× better than MC3" means the same thing in two studies that both
contain MC3; "70th percentile" does not.

This also resolves something the original plan got wrong. It asked for every
headline to be reported on both responses, as corroboration. That is vacuous for
rank metrics: within a block the anchor is a constant, so `anchor_relative` is a
strictly monotonic transform of the same value `rank_pct` ranks. Measured across
all 25 scorable tier-A blocks, their within-block Spearman is **exactly 1.0000**
on both bases. They are one construction viewed two ways. Rank metrics cannot
distinguish them, and only a magnitude-sensitive analysis — this one — can use
what `anchor_relative` adds.

## The data

| | |
|---|---|
| Rows | 6,912 (6,884 with complete four-component mol%) |
| Blocks | 28 |
| Distinct lipids | 2,061 |
| Publications | 16 |

Tier A only, because `anchor_relative` exists only where a block contains a
benchmark lipid.

## Identifiability, checked before committing

**Lipid and block effects are separable.** 988 of 2,061 lipids (47.9%) appear in
more than one block, and those lipids carry 5,519 of 6,912 rows — 80%. One lipid
(MC3) spans 13 blocks. Without that crossing the two terms would be confounded
and the decomposition unidentifiable; with it, both are estimable.

**The formulation-ratio term is weaker, and this is the binding limitation.**
Composition varies within only **12 of 26** blocks; in the other 14 every
formulation shares the same mole percentages, so those blocks contribute nothing
to estimating a ratio effect. The ratio term is therefore estimated from under
half the blocks and must be reported with that denominator, not as though it
used all 6,884 rows.

**Helper-lipid identity is not testable at all.** Fourteen distinct helper
lipids exist across the whole mRNA set, so composition variance lives in the
ratios and not in which helper was chosen. Frame the analysis in ratio space and
say so, rather than implying helper choice was tested.

## The basis split is load-bearing here

`anchor_relative_basis` takes two values:

| Basis | Blocks | Meaning |
|---|---|---|
| `log2_ratio` | 13 | log2(value / anchor median) |
| `log_difference_native_base` | 12 | value − anchor median, in the endpoint's own log base |

For a rank metric this did not matter: within a block the basis is constant, and
Spearman is invariant to it. **For a variance decomposition it matters
completely.** A log2 ratio and a difference in an unrecorded log base are not the
same unit, so pooling them into one variance model would partition variance
across a scale change — a meaningless number.

Fit the two bases **separately** and compare the partitions. If they agree, that
is strong evidence the result is about the data rather than the scale. If they
disagree, report both and do not average them.

## Steps

- [ ] **Fit the variance-components model, separately per basis.**
      `anchor_relative ~ (1 | chem_id) + (1 | block_id) + ratio terms`, by REML.
      Report the proportion of variance attributable to lipid identity, to
      formulation ratios, and to block.
- [ ] **Restrict the ratio term to the 12 blocks where composition varies**, and
      state that denominator. Fitting it across all 26 would silently estimate
      it from a subset while reporting the full row count.
- [ ] **Cross-check by ablation.** Re-run the Task 1.1 grid with each feature
      block dropped. The performance drop from removing structure, versus
      removing formulation, is an independent estimate of the same quantity by a
      different route. Agreement between the two is worth more than either alone.
- [ ] **Decompose within endpoint class** as well as pooled. Luminescence
      dominates; if the partition is unstable across classes, the pooled number
      is an average over incomparable things.
- [ ] **Report the block-effect share prominently.** If block explains
      substantially more than chemistry, that is the strongest available framing
      for the paper: the field models lipid structure while the dominant term
      sits elsewhere.

## How this interacts with Task 1.1's result

The leakage demonstration already points the same way. GBM on luminescence
scored 0.693 under a random split, 0.556 grouped by chemistry, and 0.261 under
leave-one-publication-out, with per-fold values running from −0.41 to +0.90 and
10 of 34 folds below zero. That spread is consistent with a large study effect.

If the decomposition independently finds block variance dominating, the two
results corroborate each other by different methods — which is the corroboration
the original plan sought from the two responses and could never have obtained
there, because those two responses are the same ordering.

## What this cannot answer

Tier A is 28 blocks and 16 publications. That is a reasonable base for a
variance partition but a thin one for subgroup claims. Report the partition
pooled and by basis; resist splitting it further by delivery target or model
system, where the per-cell counts will not support it.
