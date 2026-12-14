# Response to the reviewer

We thank the reviewer for a review that identified the two experiments this
manuscript most needed. Both have been carried out under the frozen splits
already released with the paper, and both changed the manuscript: one of them
falsified a prediction we had made in the text, which we report as such below.
All new numbers come from the same frozen database (SHA-256 `26a14769…cb02dd4`)
and the same split seed as every other number in the paper.

---

## Major point 1 — no published or modern architecture was tested

**Done.** A directed message-passing neural network (the Chemprop D-MPNN,
Yang et al. 2019) is now fitted from scratch under the frozen splits, at
published defaults and untuned, with the formulation block and stored
descriptors as global features and the molecular graph in place of the
fingerprint. It is reported in the new Section 3.12 and in Table R1.

It behaves like the other two classes: within-block Spearman **0.568** under a
random split, **0.555** grouped by chemistry and **0.244** with a study held
out, against 0.677 / 0.535 / 0.261 for gradient boosting over Morgan
fingerprints. Its scrambled-label control is at chance (median −0.006 across 34
folds, 95% CI [−0.028, +0.035]), so the learned representation is not encoding
block identity. On the thirteen zero-overlap studies it scores **−0.042**
([−0.193, +0.124]), which is its own scrambled control's performance.

This removes the objection we could not previously answer — that the collapse
might be a property of Morgan fingerprints or of tree ensembles rather than of
the data. It does not, and we do not claim it does, settle the published models
themselves: their training data remain inside this benchmark, so only a
retraining of AGILE under these splits would do that, and Section 5 now says
so explicitly. We also note, as Section 3.9 already did, that this benchmark
cannot rank architectures — the three sit within 0.11 of one another on every
split against a detectable difference of 0.20, so we report their agreement
rather than their ordering.

Because PyTorch is not part of the frozen environment, the graph model alone
was fitted in a separate environment that inherits the first unchanged and adds
only PyTorch. Section 2.2.8 now states this; every other number in the paper
still derives from the environment it was computed in.

## Major point 2 — the representation fix was diagnosed but never tested

**Done, and the result was not what we predicted.** Six structural encodings
are now compared under the frozen splits, differing in the structure block
alone: binary Morgan r=2 (the paper's), count-based Morgan at r=2, r=3 and r=4,
an explicit 38-term physicochemical parameterisation, and counts together with
it. New Section 3.11, Table R1, Figure 7.

**The diagnosis holds and the fix works.** Of the 1,851 chemistry-grouped
held-out structures, the 1,262 (68.2%) colliding under the binary fingerprint
fall to 226 (12.2%) under counts, 174 (9.4%) at r=3, 127 (6.9%) at r=4 and 57
(3.1%) under the physicochemical vector; counts plus that vector leave 48
(2.6%).

**Two things we must correct.** First, the 68.2% is a property of the
*fingerprint block*, and the model is never given that block alone — eight
stored descriptors sit beside it, and molecular weight by itself separates a
C12 from a C18 tail. Over the whole structure block the model actually
receives, the collision rate under the paper's own encoding is **12.2%, not
68.2%**. Section 3.5 overstated the consequence and now reports both figures.

Second, we predicted in the submitted text that the chemistry-grouped figure of
0.535 was *an upper bound* that would fall once the collisions were removed.
**It rises.** Count fingerprints at r=4 reach 0.613 and every richer encoding
scores higher under every split. The collisions were real; removing them was
not what moved the score, the added information was. The sentence claiming an
upper bound has been replaced, and the limitation in Section 4.4 rewritten,
rather than quietly softened.

**What does not change is the gap**, which is the paper's claim: holding the
representation fixed and varying only the split moves within-block Spearman by
0.359 to 0.463 across the six encodings, against 0.416 for the one used
throughout.

**The actionable result the reviewer asked for.** On the thirteen zero-overlap
studies, the binary fingerprint's −0.086 rises to +0.011 (counts), +0.082
(r=3), +0.043 (r=4) and +0.032 (counts + physchem). The physicochemical vector
alone reaches **+0.109, 95% CI [+0.003, +0.203]**, with 10 of 13 folds above
zero (one-sided sign test, p = 0.046) — the only configuration of the eight tested whose
interval excludes zero, and a shift of +0.195 from the binary fingerprint,
above the 0.152 detectable at 80% power on these folds.

We report this as a lead and not a result, for three reasons stated in the
text: eight configurations were examined, so one interval resting on its lower
bound is near what multiple testing produces by chance; the scrambled-label
control sits at +0.019 rather than zero on these same folds; and +0.109 is a
weak correlation. What we think it is worth saying is the direction: the first
sign of anything crossing a library boundary in this benchmark comes from
describing the lipid physically — tail lengths, Tanford volume, a packing
proxy, basicity — and not from a larger or finer fingerprint, which is where
most current effort goes. Section 5 now specifies that experiment rather than
posing it as an open question.

On pKa specifically: no validated predictor was available in the frozen
environment, and we judged a mis-specified pKa model worse than an honest
stand-in, so basicity is represented by its structural determinants (count and
substitution of basic nitrogens, the Gasteiger partial charge on the most basic
of them, and the bond distance from it to an ester oxygen). Section 2.2.1
labels these, the head-group area and the packing parameter as proxies, and
says what each would need to become a measurement.

## Major point 3 — the `[ADD DATABASE REF HERE]` placeholder

**Fixed.** The database is our own, assembled for this programme of work and
described in a companion manuscript in preparation, now cited at that point in
Section 2.1 with the comparability layer's relationship to it stated (the layer
is additive and modifies no row). The citation will be replaced with the
preprint DOI as soon as the companion paper is posted.

## Major point 4 — the variance decomposition ambiguity

**Resolved further than we expected, by an argument plus a subgroup analysis.**

The scale basis *cannot* be the cause, for an arithmetic reason we had missed.
`anchor_relative` is log2 of the ratio to the anchor when the endpoint is
linear, and a difference of already-logarithmic values in base *b* when it is
not — which is log2 of the same ratio divided by log2 *b*. The two bases
therefore differ by a multiplicative constant, and multiplying a response by a
constant scales every variance component equally and leaves every proportion
unchanged.

What differs is composition, and it differs by more than the partition does.
The log2-ratio subset pools **thirteen endpoint classes** whose median
within-block standard deviations run from 0.18 (recorded pKa) to 3.56
(toxicity); it holds a median of **5 lipids per block**; and its between-block
SD exceeds its median within-block SD by 2.6× (1.52 against 0.58). The
native-base subset is **95% a single endpoint class**, holds a median of **96
lipids per block**, and has that ratio the other way round (0.78 against 1.00).
A decomposition partitions exactly that ratio. This is the answer to the
reviewer's question of whether specific high-variance assay types dominate one
basis: they do, and they dominate the one with the anomalously low lipid term.

Two checks confirm it is composition rather than scale. Restricting each basis
to lipids measured in two or more blocks — the condition under which a crossed
lipid effect is identified at all — leaves the disagreement intact (1.3% vs
37.6%), and recurrence is similar between the subsets (46% vs 56%), so that is
not the explanation either. Refitting within the log2-ratio basis on
progressively larger blocks moves its lipid term from 7.3% to zero, a movement
comparable to the gap between the bases, produced with the basis held fixed.

Section 3.8 now carries this, Section 4.2 is rewritten to say the division is
not identified and why no reweighting would identify it, and Section 4.4 states
the limitation. We also added the recommendation that follows for anyone
fitting such a model: decompose within a single endpoint class, on blocks large
enough to hold chemical contrast, and report the subset's composition beside
the partition.

---

## Minor points

**Duplicated text.** Both duplications (the clause in Section 1 and the
sentence in Section 2.1) are fixed. Both were paste artefacts from the previous
revision round, where replacement text was inserted above the sentence it
replaced. We now check for verbatim repeated sentences before compiling.

**Figure 4 "permitsa".** We checked the figure source and the compiled PDF:
the title is "How much of a lookup the split permits", and the string
"permitsa" appears in neither. What the reviewer saw is the PDF text layer —
the right panel's rotated y-axis label follows the left title immediately in
reading order, so copying from the PDF concatenates them. Nothing is
mis-rendered on the page, so we have left the figure unchanged; we would be
happy to add panel separation if the extraction artefact is a concern.

**Data availability.** Section 2.2.8 now states that the frozen database is
deposited under the SHA-256 recorded with the splits, and that the layer, the
splits, the harness and the analysis scripts — including the new representation
sweep, the collision diagnostic and the graph baseline — are released. The
deposit and the anonymised review repository are being prepared and the
identifiers will be inserted before resubmission. We note that the loader
already verifies the database hash on every invocation and refuses to run on a
mismatch, so a reproduction either matches the state reported here or stops.

---

## Summary of what changed in the manuscript

| Section | Change |
|---|---|
| Abstract | representation sweep and graph-network results; architecture caveat narrowed |
| 1 | duplicated clause removed; one sentence on the two new experiments |
| 2.1 | duplicated sentence removed; database citation added |
| 2.2.1 | the six representations and the physicochemical parameterisation |
| 2.2.2 | graph network added, replacing the paragraph declining one |
| 2.2.7 | the subgroup design for the variance question |
| 2.2.8 | the second environment; data availability |
| 3.5 | collision rate corrected to the fingerprint and the full block; "upper bound" claim withdrawn |
| 3.8 | the constant-factor argument and the composition analysis |
| **3.11 (new)** | the representation sweep |
| **3.12 (new)** | the graph network |
| 4.1 | "no configuration beats chance" narrowed to its one exception |
| 4.2, 4.4 | variance limitation rewritten; representation limitation corrected |
| 4.3 | fourth recommendation: report your representation's collision rate |
| 5 | second question partly answered, and the next experiment specified |
| 6 | conclusions updated |
| **Table R1, Figure 7 (new)** | the sweep |
