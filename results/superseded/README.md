# Superseded results

Produced by `submit_array2.sh` under an earlier freeze. Not used by any figure
or table, and not refreshed, for two reasons.

**The anchor_relative runs are redundant for rank metrics.** Within a block the
anchor is a constant, so `anchor_relative` is a monotone transform of the same
value `rank_pct_in_block` ranks: measured within every block their Spearman is
exactly 1.0000. Any rank-based metric therefore returns identical numbers on
both, and these runs reproduce the rank results rather than corroborating them.
They were commissioned on the assumption that two responses would provide
independent evidence; that assumption was wrong, and the reasoning is recorded
in `docs/task_1_4_variance_decomposition.md`.

The only column that genuinely differed was `r2_pooled`, which is
magnitude-sensitive. It was not used.

**The linear structure_free runs** were superseded by the ablation array, which
covers the same comparison with consistent naming and a single model class.

Kept rather than deleted so the record of what was run is complete.
