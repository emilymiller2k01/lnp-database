#!/usr/bin/env bash
# Pull the whole LNP project + data from Iridis onto an external SSD.
#
# RUN THIS ON YOUR LAPTOP, not on Iridis — Iridis cannot see the SSD.
#
#   ./fetch_to_ssd.sh /Volumes/MySSD        # macOS
#   ./fetch_to_ssd.sh /media/em3g20/MySSD   # Linux
#
# Safe to re-run: rsync resumes partial transfers and skips what is already there.
# Expected total: ~13.3 GB core, ~16.3 GB with the optional old DB snapshots.

set -euo pipefail

SSD="${1:?usage: $0 /path/to/ssd/mountpoint}"
REMOTE="${REMOTE:-em3g20@loginX002.iridis.soton.ac.uk}"
DEST="$SSD/lnp"

[ -d "$SSD" ] || { echo "No such mount point: $SSD" >&2; exit 1; }

mkdir -p "$DEST/lnp_data"

# rsync flags: archive, human-readable, progress, resume partial files,
# and skip anything already transferred with a matching size+time.
RS=(rsync -avh --progress --partial --partial-dir=.rsync-partial)

echo "=== 1/4  Project tree: code, manuscripts, figures, data/ (~1.25 GB) ==="
# Includes the .git directory, so the repo comes with its history.
# structures/ is excluded on purpose — it is redundant with conformers.sdf.
"${RS[@]}" --exclude 'structures/' --exclude '__pycache__/' \
  "$REMOTE:/home/em3g20/lnp/" "$DEST/project/"

echo "=== 2/4  Live database and 3D targets (~2.2 GB) ==="
"${RS[@]}" \
  "$REMOTE:/scratch/em3g20/lnp_data/lnp.db" \
  "$REMOTE:/scratch/em3g20/lnp_data/lnp_3d_targets.tsv" \
  "$REMOTE:/scratch/em3g20/lnp_data/lnp_phase0.db" \
  "$REMOTE:/scratch/em3g20/lnp_data/lipid_sources.csv" \
  "$DEST/lnp_data/"
"${RS[@]}" \
  "$REMOTE:/scratch/em3g20/lnp_data/thesis_figures" \
  "$REMOTE:/scratch/em3g20/lnp_data/ontology_review" \
  "$DEST/lnp_data/"

echo "=== 3/4  Conformer store: 9.8 GB single SDF + index — the long one ==="
# One big file, so it streams at full link speed rather than crawling
# through 619k small files. Resumable if the connection drops.
"${RS[@]}" \
  "$REMOTE:/home/em3g20/lnp_data_staging/conformers.sdf" \
  "$REMOTE:/home/em3g20/lnp_data_staging/conformers.sdf.idx" \
  "$DEST/lnp_data/"

echo "=== 4/4  Optional: older DB snapshots (~3.0 GB) ==="
if [ "${WITH_BACKUPS:-0}" = "1" ]; then
  mkdir -p "$DEST/lnp_data/backups"
  "${RS[@]}" \
    "$REMOTE:/scratch/em3g20/lnp_data/lnp_backup_pre_ontology.db" \
    "$REMOTE:/scratch/em3g20/lnp_data/lnp.db.backup_before_cargo_reclassify_20260915_155158" \
    "$REMOTE:/home/em3g20/lnp_data_staging/lnp.db.backup-20261208T154532" \
    "$DEST/lnp_data/backups/"
else
  echo "    skipped (re-run with WITH_BACKUPS=1 to include them)"
fi

echo
echo "=== Verifying ==="
if command -v sqlite3 >/dev/null 2>&1; then
  echo "Row counts (expect 36604 formulations, 619317 lipids):"
  sqlite3 "file:$DEST/lnp_data/lnp.db?mode=ro" \
    "select 'formulations', count(*) from formulations
     union all select 'lipids', count(*) from lipids
     union all select 'experiments', count(*) from experiments;"
else
  echo "sqlite3 not installed locally — skipping row-count check."
fi
echo
echo "Conformer store size (expect 9800945378 bytes):"
wc -c < "$DEST/lnp_data/conformers.sdf"
echo
echo "Done. Everything is under $DEST"
echo "See $DEST/project/DATA_MANIFEST.md for what is where and what was skipped."
