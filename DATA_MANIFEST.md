# LNP project — data manifest and off-cluster copy

Written 2026-12-14, ahead of the week-long Iridis outage. This records where every
piece of the project lives on the cluster, what gets mirrored to the external SSD,
and how to verify the copy once it lands.

## Where things live on Iridis

| What | Path | Size |
|---|---|---|
| Code, SQL, SLURM scripts, manuscripts | `/home/em3g20/lnp` (git repo) | 43 MB |
| Input datasets | `/home/em3g20/lnp/data` | 1.2 GB |
| **Live SQLite database** | `/scratch/em3g20/lnp_data/lnp.db` | 1.03 GB |
| 3D target list | `/scratch/em3g20/lnp_data/lnp_3d_targets.tsv` | 85 MB |
| Phase-0 database | `/scratch/em3g20/lnp_data/lnp_phase0.db` | 1.10 GB |
| Thesis figures | `/scratch/em3g20/lnp_data/thesis_figures` | 820 KB |
| Ontology review CSVs | `/scratch/em3g20/lnp_data/ontology_review` | 10 KB |
| **Conformer store (SDF + index)** | `/home/em3g20/lnp_data_staging/conformers.sdf{,.idx}` | 9.8 GB |
| Older DB snapshots | `/scratch/em3g20/lnp_data/lnp_backup_pre_ontology.db`, `lnp.db.backup_before_cargo_reclassify_20260915_155158`, `/home/em3g20/lnp_data_staging/lnp.db.backup-20261208T154532` | 3.0 GB |

### Deliberately NOT copied

`/scratch/em3g20/lnp_data/structures/` holds 619,026 loose `lipid_<id>.mol` files
(~9.8 GB). Every one of them is already inside `conformers.sdf`, verified atom-for-atom
on 2026-12-08. Copying 619k small files over a network link would take many hours and
gains nothing — read conformers through `ConformerStore().mol(lipid_id)` from
`conformer_store.py` instead. See `CONFORMER_CONSOLIDATION.md`.

## Verifying the copy

The live database should report exactly these row counts (checked 2026-12-14):

```
source_datasets                47
formulations                36604
experiments                 39562
physicochemical_measurements 2647
lipids                     619317
lipid_structure_files      663249
publications                  416
```

Check on the laptop with:

```bash
sqlite3 "file:$SSD/lnp_data/lnp.db?mode=ro" \
  "select count(*) from formulations; select count(*) from lipids;"
```

The conformer store should hold 618,976 records; `conformers.sdf.idx` is the byte-offset
index and is useless without the SDF beside it, so keep the pair together.

## Paths to change when working off-cluster

The analysis scripts take the database path as a positional argument and the project's
scripts hardcode `/scratch/em3g20/lnp_data`. On the laptop, point them at the SSD copy —
`conformer_store.py` and `register_3d_structures.py` are the two that most often need it.

## Coming back: syncing the SSD to Iridis after the outage

`sync_back_to_iridis.sh` handles the return trip. Run it on the laptop; it is a **dry run
by default** and transfers nothing until you pass `APPLY=1`.

```bash
./sync_back_to_iridis.sh /Volumes/Elements           # show the plan
APPLY=1 ./sync_back_to_iridis.sh /Volumes/Elements   # do it
```

The payload splits three ways, because the parts travel differently:

| Part | How it travels | Why |
|---|---|---|
| Code, results, figures, manuscripts | git push, then `git pull --ff-only` on Iridis | all tracked; git gives history and conflict detection |
| `data/`, `logs/` | rsync, no `--delete` | gitignored, so git cannot carry them |
| Databases, `lnp_3d_targets.tsv`, `lipid_sources.csv` | uploaded to `$RDATA/incoming/`, promoted by hand | overwriting a live database on a guess is unrecoverable |
| `conformers.sdf` | not re-uploaded | 9.8 GB; fold new conformers in with `conformer_store.py append` instead |

Safety properties worth knowing, since they are the reason the script exists rather than
a bare rsync:

- It **refuses to run** if either working tree is dirty, so nothing is silently clobbered.
- It **backs up the cluster's database** to `incoming/*.cluster-pre-sync-*` before
  uploading anything.
- It **never swaps the live database**. The new file lands in `incoming/` and the script
  prints the row-count check and `mv` commands for you to run deliberately.
- rsync runs **without `--delete`**: a file present on the cluster but missing on the SSD
  is far more likely to be an incomplete copy than a deliberate deletion. Prune by hand.
- Files still matching their 2026-12-14 checksums are reported `unchanged` and skipped, so
  a week where you only touched code costs one git pull and nothing else.

Before promoting a returned database, check `lnp.db-wal` on the cluster is empty. A
non-empty WAL means the old database had uncommitted work that a `mv` would strand.
