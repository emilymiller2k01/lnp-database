# Conformer consolidation: 619k loose `.mol` files → one SDF

## Why

Scratch stopped accepting writes. Not because it was full — ~600 GB was free —
but because it was over its **inode** (file-count) limit with the grace period
expired:

```
Scratch space used (GB):        1851/2454/2668
Scratch number of files used:   1655697/1524000/1728800  [EXPIRED]
```

`/scratch/em3g20/lnp_data/structures` held **618,976** `lipid_<id>.mol` files —
**37% of the entire soft limit** — for ~9.7 GB of data. Consolidating them into
one multi-record SDF plus a byte-offset index turns 618,976 inodes into 2 while
keeping O(1) random access.

## Design

```
conformers.sdf       concatenated V2000 MOL blocks, one record per lipid.
                     Title line = "lipid_<id>" (the generator left it blank),
                     plus a `>  <lipid_id>` data field, then `$$$$`.
                     Uncompressed, so records stay seekable.
conformers.sdf.idx   TSV: lipid_id, offset, mol_len, rec_len
```

Reading a conformer is `seek(offset); read(mol_len)`. The file is a valid
standard SDF, so `Chem.SDMolSupplier` also iterates it whole — verified.

**No schema change.** A record is addressed by (file, record key). The file is
`lipid_structure_files.local_path`; the record key is the `lipid_id` the row
already carries. Every `mol` row's basename was already exactly
`lipid_<lipid_id>.mol` (checked: 0 of 643,971 rows deviated), so `lipid_id`
determines the record completely.

**`file_type` stays `'mol'`.** The record is still a MOL block; only its
container changed. This is a deliberate departure from the original plan to
widen readers to `file_type IN ('mol','sdf')` — keeping the value means the
four `file_type='mol'` queries in `export_figure_data.py` need no edit at all,
and nothing downstream has to learn new vocabulary.

**Byte offsets live only in the index**, never in the database, so appending to
the store can't leave the database holding a stale offset.

## Order of operations — this ordering is forced

```
1. sbatch submit_conformer_build.sh          build + verify (writes to /home)
2. python3 free_structure_inodes.py <dir> --apply     delete loose files
3. mv the SDF + .idx onto scratch
4. python3 repoint_conformer_paths.py <db> --apply    update the database
```

Step 1 writes to `/home/em3g20/lnp_data_staging/`, **not** scratch, because
scratch won't create even one new file right now (`touch` → "Disk quota
exceeded"). Home has room: 84/110 GB and 116k/164k inodes, so a ~9.7 GB file
and 2 inodes fit.

Step 4 must come after step 2 **only while scratch is over quota**: the
database is in WAL mode, so SQLite has to create `-wal` and `-shm` files
beside it, which fails when no inode can be allocated.
`repoint_conformer_paths.py` probes for this up front and refuses with an
explanation rather than failing halfway — so if scratch becomes writable by
any route, step 4 can run immediately and independently of step 2.

> **Correction (2026-12-08).** This document first said the database was in
> `delete` journal mode. It is in **WAL** mode (header byte 19 = 2). The wrong
> reading came from querying `PRAGMA journal_mode` over an `?immutable=1`
> connection, which reports a default instead of the file's real mode; with
> `?mode=ro` it correctly reports `wal`. The conclusion was unaffected — WAL
> needs two sidecar files, so an inode-exhausted filesystem still blocks
> writes — but read journal mode with `mode=ro`, not `immutable=1`.

## Safety

Every destructive step verifies independently rather than trusting the previous
step's word:

- **Build** (`--verify-all` in the sbatch script) re-reads all 618,976 source
  files and compares atom counts and *every atom's coordinates* against the
  stored record (tolerance 1e-4 Å).
- **Deletion** (`free_structure_inodes.py`) does its own verification pass
  before deleting anything, and refuses the whole batch if a single record
  mismatches. Tested: a 0.5 Å drift in one atom of one file blocked all 60
  deletions in the test fixture. It also never deletes a file whose `lipid_id`
  isn't in the store, and preserves the 50 `shard_*_failure_reasons.tsv`
  provenance files.
- **Repoint** writes a complete rollback `.sql` — all 643,971 original rows
  with their original `file_id`s and paths — *before* changing anything, and
  aborts if that file can't be written. Tested: the rollback restored the test
  table to a byte-identical state (SHA-256 match on the full row dump).
- **Last resort**: embedding is seeded (ETKDGv3, `randomSeed=42`), so these
  conformers are reproducible from the SMILES in the database. The checks above
  exist to avoid ever needing that.

Nothing in steps 1–3 touches the database. Nothing in step 4 touches the
12,498 `rtf` and 6,780 `prm` rows from LNPDB.

## Database effect of step 4

| | before | after |
|---|---|---|
| `mol` rows | 643,971 | 618,976 |
| distinct `lipid_id` | 618,976 | 618,976 |
| distinct `local_path` | 620,974 | 1 |
| `rtf` / `prm` rows | 12,498 / 6,780 | unchanged |

The 24,995 excess rows are duplicate registrations: 22,997 exact
`(lipid_id, local_path)` repeats plus 1,998 rows left over from an early run
that wrote into `/home/em3g20/lnp/structures` (now empty, and all 1,998 lipids
are also registered on scratch, so nothing is lost by dropping them).

**Lipid coverage does not change** — 618,976 distinct lipids with a 3D
structure before and after. That matters because every published figure and
table counts coverage with `SELECT DISTINCT lipid_id`, so no published number
moves.

Reconciliation was clean before any of this: 618,976 files on disk, 618,976
registered lipids, 0 registered-but-missing, 0 on-disk-but-unregistered.

## Code

| file | role |
|---|---|
| `conformer_store.py` | the store: `ConformerStore` (read), `build`/`append` (write), `existing_ids` (resume), CLI `build`/`append`/`stat` |
| `submit_conformer_build.sh` | sbatch wrapper for the build (I/O-heavy — not a login-node job) |
| `free_structure_inodes.py` | the destructive step, verified and dry-run by default |
| `repoint_conformer_paths.py` | the database update, with rollback, dry-run by default |

### Reading a conformer

```python
from conformer_store import ConformerStore
store = ConformerStore()            # honours $LNP_CONFORMER_SDF
if 3130 in store:
    mol   = store.mol(3130)         # RDKit Mol with its conformer
    block = store.molblock(3130)    # raw MOL text
```

## Reader audit

**Changed:**

- `generate_3d_parallel.py` — `fetch_targets` resumed by testing
  `out_path.exists()`. With the loose files gone that would have re-embedded
  all 619k conformers. Now calls `existing_ids(loose_dir=out_dir)`, which
  unions the staging directory with the store. Verified: with an empty output
  directory and 70 store records + 3 new lipids as input, it skips 70 and
  queues 3.
- `enrich_lipids.py` — same resume bug (`generate_3d_dir.glob("lipid_*.mol")`),
  same fix.
- `register_3d_structures.py` — globbed loose files and registered per file.
  Now builds `{lipid_id: path}` from the loose directory *and* the store, with
  the store winning when both have it (that's the durable copy). `structures_dir`
  is now optional. Still idempotent; verified against a test database including
  the already-registered path and store-only mode.
- `run.sh` — documents the new `conformer_store.py append --delete` step after
  the shard array, so freshly embedded conformers get folded in instead of
  accumulating inodes again.

**No change needed** (all of these count rows or `DISTINCT lipid_id`; none ever
opens a structure file, and `file_type='mol'` is preserved):
`export_figure_data.py`, `make_schema_figure.py` (lists column names for a
diagram; doesn't even mention `local_path`), `profile_db.py`,
`make_supp_S1_S3.py`, `analysis/reviewer_round/reviewer_response_analyses.py`.

Worth noting: a repo-wide search for `MolFromMolFile` finds it **only** in the
new scripts. No analysis or figure code has ever opened one of these `.mol`
files — they were generated and registered but never read downstream. So the
consolidation carries essentially no risk to any published result; it is
protecting a dataset whose value is prospective.
