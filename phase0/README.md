# Phase 0 — comparability foundations

Builds the infrastructure every downstream paper depends on. Additive only: no
existing column or row in the database is modified, except that regenerated
InChIKeys are backfilled into rows that had none.

**Run against a copy, never the live database.**

```bash
cp /scratch/em3g20/lnp_data/lnp.db /scratch/em3g20/lnp_data/lnp_phase0.db
PY=/home/em3g20/.conda/envs/lsd/bin/python     # the env that has RDKit
DB=/scratch/em3g20/lnp_data/lnp_phase0.db
```

Every script defaults to a dry run and needs `--write` to touch anything.

## Order

```bash
# 1. chemical identity  (~5 min: 619k row updates)
$PY phase0_01_resolve_identity.py $DB            # dry run
$PY phase0_01_resolve_identity.py $DB --write

# 2. benchmark lipids  (two stages, human in the middle)
$PY phase0_02_reference_lipids.py $DB --propose
#    -> review phase0_reference_lipid_review.csv, set confirm_yes_no and anchor_rank
$PY phase0_02_reference_lipids.py $DB --load phase0_reference_lipid_review.csv --write

# 3. endpoint ontology
$PY phase0_03_endpoint_ontology.py $DB           # dry run + coverage report
$PY phase0_03_endpoint_ontology.py $DB --write
#    -> hand-classify phase0_endpoint_unmapped.csv if you want the last few percent

# 1b. skeleton merges (auto-decided from the InChIKey, then applied)
$PY phase0_01b_apply_skeleton_merges.py $DB phase0_skeleton_merge_review.csv --classify
$PY phase0_01b_apply_skeleton_merges.py $DB phase0_skeleton_merge_review.csv --write

# 5. withhold lipids whose source label is ambiguous
$PY phase0_05_exclusions.py $DB --write

# 6. repoint records whose structure is demonstrably wrong
$PY phase0_06_corrections.py $DB --write

# QA: names whose structures disagree (re-runnable; marks resolved ones)
$PY phase0_qa_structure_conflicts.py $DB

# 4. comparability layer + frozen splits  -- RUN LAST, and after any of 1b/5/6
$PY phase0_04_comparability.py $DB --write
```

Step 4 depends on 1, 2 and 3. Rerunning step 4 is safe and idempotent; it
rebuilds `experiment_standardised` and the two split tasks from scratch.

## What gets added

| Object | Kind | Purpose |
|---|---|---|
| `lipids.chem_id` | column | resolved chemical entity; **the only safe grouping key for splits** |
| `lipids.skeleton_inchikey` | column | stereochemistry-invariant key for near-identity lookups |
| `reference_lipids` | table | benchmark lipids, keyed on InChIKey, defining tier A |
| `endpoint_ontology` | table | 689 raw `value_name` strings → class, direction, scale |
| `experiment_standardised` | table | block, tier, and the cross-comparable responses |
| `benchmark_splits` | table | frozen folds (schema already existed, was empty) |
| `excluded_lipids` | table | (source, lipid) pairs withheld for an ambiguous label |
| `lipid_corrections` | table | formulations repointed to a corrected structure |

## The two cross-comparable responses

`experiment_standardised` carries two, because they rest on different
assumptions and a result should hold under both:

- **`rank_pct_in_block`** — 0..1, always available for tiers A and B.
  Distribution-free, but discards magnitude and assumes the blocks being
  compared screened libraries of comparable difficulty.
- **`anchor_relative`** — tier A only, 3,379 of 5,792 rows. Magnitude is
  preserved, but it needs a benchmark lipid in the block and a value the
  operation is defined on.

Both are oriented so **higher means better delivery**, using
`endpoint_ontology.higher_is_better`. The sign is applied *after* the
anchor-relative quantity is computed from raw values, never before: a ratio
taken on a negated scale is meaningless, and every flipped endpoint
(silencing, ED50) would otherwise fail a positivity guard and silently vanish.

`anchor_relative_basis` records how each value was derived:

| Basis | When | Meaning |
|---|---|---|
| `log2_ratio` | linear scales, value and anchor both > 0 | log2(value / anchor median) |
| `log_difference_native_base` | `scale_type = log_ratio` | value − anchor median |

The second exists because endpoints like `log luminescence` are *already*
logged, so the log-ratio is a difference, not a quotient. Their log base is not
recorded in the source, which is why the column is labelled rather than assumed
to be base 2 — do not mix the two bases in one regression without rescaling.

The remaining 2,413 tier-A rows are NULL by design: endpoints such as
`FFL silencing` take non-positive values on a linear scale, where no log-ratio
is defined. Those fall back to rank.

## Results on the current database

| | |
|---|---|
| Standardised rows | 35,987 |
| Tier A / B / C / D | 9,297 / 22,360 / 170 / 4,160 |
| **A+B usable for cross-lipid comparison** | **31,657 (88.0%)** |
| Anchors | 15, each verified against its CAS formula |
| Endpoint coverage | 98.7% of experiments, 19 classes |
| Study folds (`loso_publication`) | 46 |
| `grouped_chem` leakage | 0 |

Identity: 619,313 lipid rows to 619,049 entities. 264 collapse, and **235 of the
full-InChIKey groups hold more than one `lipid_id` carrying experiments** -- each
a molecule that would have appeared in both train and test under a
`lipid_id`-grouped split.

Endpoints: 400 of 689 strings mapped. The unmapped remainder is 289 strings over
490 experiments, all one-off histology and haematology readouts.

The iPhos labels resolved as follows. `iphos_targets.csv` is a 44 base-lipid x 13
plate matrix of ordinal activity tiers 0-3; `y1` is that tier, `y2` is `y1 >= 2`
(76+13 = 89 positives), and `raw_plate_hit` is the same variable loaded again from
the wide-format file. Higher means more active. `y2` and `raw_plate_hit` are
flagged `redundant_with = 'y1'` and excluded from step 4: keeping them would
triple-count 572 measurements and, because `raw_plate_hit` sits under a different
`source_dataset`, would leak identical values across a leave-one-study-out split.

### Exclusions (12 labels, 184 experiments)

Six `lnp_ml` branched-ester (amine, tail) pairs and six `lnpdb` library codes map
to more than one structure *within a single source*, so no row under them can be
attributed with confidence. Both variants of each go, rather than keeping a
majority -- the label is what is ambiguous.

Scope matters here. Step 1 collapses lipids on canonical SMILES, so one
`lipid_id` is referenced by formulations from several sources. Excluding by
`chem_id` withheld 235 experiments from `lnpdb` and `xue2024` whose
identification was never in question -- more than half the total. Exclusions are
therefore keyed on **(formulation source, lipid_id)**.

### Corrections (2 sources, 201 experiments)

`im2024_crispr_cas9_lnp` records DLin-MC3-DMA as C42H77NO2 (628.1), one CH2 short
in one linoleyl tail. The paper's Materials section names the full IUPAC compound
purchased from MedKoo, and building that name yields the correct structure
(C43H79NO2, 642.1, CAS 1224606-06-7). `lu2025_spleen_tropic_lnp` references the
same erroneous lipid row, so the error had propagated into a second study.

Corrections are a remap, not an edit: both lipid rows survive as loaded, so the
evidence that a source recorded something different is preserved and
`UNIQUE(canonical_smiles)` is not violated.

## Two things needing a decision

**The reference set is provisional.** Only 7 anchors are currently confirmed,
using a stated placeholder rule (entries spanning ≥2 publications). Tier A
grows as more are confirmed. The proposal step surfaced a genuine data-quality
problem that must be resolved first: several benchmarks appear under more than
one InChIKey *first block*, meaning different constitutions carry the same name.

- MC3 — `NRLNQCOGCKAESA` (11 pubs, 2,247 exp) vs `JJYUKEKLTHGXTG` (2 pubs, 201 exp)
- C12-200 — `WZJASPMKFTYOPC` (2 pubs) vs `RVHYPUORVDKRTM` (1 pub, 49 exp)
- SM-102 — three distinct keys
- DLin-KC2-DMA — three stereoisomers of `LRFJOIPOPUJUMI`

The MC3-Br amine adducts are correctly distinct molecules and are not part of
this problem. ALC-0315 is present but carries no valued experiments as an
ionizable lipid, which is worth checking given its clinical status.

**Skeleton merges: resolved, 24 applied.** `phase0_01b --classify` decides
these from the InChIKey itself. Block 2 is `UHFFFAOYSA` exactly when no
stereochemistry was recorded, so a group holding one unannotated key plus
exactly one stereo-specified key is the same molecule written twice (merge),
while a group holding two different stereo-specified keys is a genuine
stereoisomer pair (keep). That decided 187 of 189: 22 merge, 165 keep.

The 165 matter: `Lee_unsat_dendrimer_4A3-4T` and `-4C` are the all-trans and
all-cis tails of one scaffold, and `A4_B4_C5` vs `A4_B5_C5` likewise. Those are
the variable the libraries were built to explore; collapsing them would erase it.

The two ambiguous groups were resolved from the LNPDB/BroadPharm catalogue.
Both supplier compounds are racemates, so each merges with the entry that fixes
the double-bond geometry but leaves the stereocentre unspecified, not with a
single enantiomer: `BP-25707` = DODMA (CAS 104162-47-2) and `BP-25708` =
DLin-KC2-DMA (CAS 1190197-97-7). Jayaraman's separate (R)- and (S)-KC2
enantiomers stay separate, since testing stereochemistry was the point of
making them.

## Why there are two split tasks

The plan asked for leave-one-publication-out folds *grouped on* `chem_id`.
Those constraints cannot both hold: anchor lipids are deliberately shared
between publications, so holding out a publication necessarily leaves some of
its molecules in training. Both tasks are therefore written:

- `loso_publication` — tests generalisation to a **new study**. Lipids crossing
  the boundary are the mechanism, not a leak.
- `grouped_chem` — tests generalisation to a **new molecule**; no `chem_id`
  appears on both sides. This is the one answering the memorisation critique.

Paper 1's leakage demonstration needs both, plus a random split as the inflated
baseline.

## Freezing

`phase0_04_comparability.py` takes `--seed` (default 20260928) and prints it.
Record the seed, the database file hash and the git commit together before
fitting any model. Splits redefined after seeing results are not splits.

## Environment note

RDKit lives in `/home/em3g20/.conda/envs/lsd` at version **2025.09.6**. The
dataset paper's Methods records RDKit **2022.09.5**. InChI generation is stable
across versions, but if canonical SMILES are ever regenerated the version
should be re-recorded, since canonicalisation is not guaranteed stable.
