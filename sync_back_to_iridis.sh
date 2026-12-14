#!/usr/bin/env bash
# Push a week of off-cluster work from the SSD back to Iridis.
#
# RUN THIS ON YOUR LAPTOP:
#   ./sync_back_to_iridis.sh /Volumes/Elements          # dry run - shows what WOULD change
#   APPLY=1 ./sync_back_to_iridis.sh /Volumes/Elements  # actually transfer
#
# Dry run is the default on purpose. Nothing moves until you pass APPLY=1.
#
# Division of labour, because the two halves travel differently:
#   * Code, results, figures, manuscripts -> git (they are all tracked)
#   * data/ and logs/                     -> rsync (gitignored, so git cannot carry them)
#   * Databases                           -> uploaded to an incoming/ directory, NEVER
#                                            written over the live file; you promote by hand
#   * conformers.sdf                      -> not re-uploaded; see the note it prints

set -uo pipefail

SSD="${1:?usage: $0 /path/to/ssd/mountpoint}"
REMOTE="${REMOTE:-em3g20@loginX002.iridis.soton.ac.uk}"
PROJ="$SSD/lnp/project"
DATA="$SSD/lnp/lnp_data"
RHOME=/home/em3g20/lnp
RDATA=/scratch/em3g20/lnp_data
STAMP="$(date +%Y%m%dT%H%M%S)"
APPLY="${APPLY:-0}"
problems=0

# Baseline checksums taken from the cluster on 2026-12-14, before the outage.
# A file still matching its baseline was not touched off-cluster and needs no transfer.
BASE_lnp_db=28e8209ad2237be503c9dabf3092732a611c2525d5534bd65f970e4dce22bfcd
BASE_phase0=26a147698bf3343b534ac71304eb451f7339391181357d884ea7a9465cb02dd4
BASE_targets=3cd7e4aca1b12b4dfb8f0f9a6fc3c3520535a01120f705919e4b29e5bc23d7eb
BASE_sources=481fbcc76565d573ffded67581df23e1bf2a8d5abbbe0e2b013c5832965a2a46
BASE_sdf=8bf6ec61358438ae61686acb47eb44bd9f5cefd21b8d316341c7855f7463ab27
BASE_sdfidx=eb1ce6c39f07e7a9aa18afeed6318b8be5196efc47e9ab18d9794dfaf4514371

if command -v sha256sum >/dev/null 2>&1; then
  hash_of() { sha256sum "$1" | awk '{print $1}'; }
else
  hash_of() { shasum -a 256 "$1" | awk '{print $1}'; }
fi

say()  { printf '\n==== %s ====\n' "$*"; }
note() { printf '     %s\n' "$*"; }
bad()  { printf '  !! %s\n' "$*"; problems=1; }

# changed <path> <baseline-hash> -> 0 if the local file differs from the baseline
changed() {
  [ -f "$1" ] || return 1
  [ "$(hash_of "$1")" != "$2" ]
}

say "Preflight"
[ -d "$PROJ" ] || { bad "No project tree at $PROJ"; exit 1; }
if ssh -o ConnectTimeout=15 -o BatchMode=yes "$REMOTE" true 2>/dev/null; then
  note "Iridis reachable at $REMOTE"
else
  bad "Cannot reach $REMOTE - is the cluster back, and is the VPN up?"; exit 1
fi

# Refuse to pull into a dirty remote tree; that is how work gets silently lost.
remote_dirty="$(ssh "$REMOTE" "cd $RHOME && git status --porcelain | head -20" 2>/dev/null)"
if [ -n "$remote_dirty" ]; then
  bad "The Iridis repo has uncommitted changes. Resolve these there first:"
  printf '%s\n' "$remote_dirty" | sed 's/^/        /'
else
  note "Iridis repo is clean"
fi
note "Iridis quota:"
ssh "$REMOTE" myquota 2>/dev/null | grep -E "space used|number of files" | sed 's/^/        /'

say "What changed on the SSD since 2026-12-14"
for spec in \
  "lnp.db:$BASE_lnp_db" \
  "lnp_phase0.db:$BASE_phase0" \
  "lnp_3d_targets.tsv:$BASE_targets" \
  "lipid_sources.csv:$BASE_sources" \
  "conformers.sdf.idx:$BASE_sdfidx" ; do
  f="${spec%%:*}"; want="${spec##*:}"
  if [ ! -f "$DATA/$f" ]; then note "absent    $f"
  elif changed "$DATA/$f" "$want"; then note "CHANGED   $f"
  else note "unchanged $f"; fi
done
if [ -f "$DATA/conformers.sdf" ]; then
  note "(skipping the 9.8 GB conformers.sdf hash; pass WITH_SDF_HASH=1 to include it)"
  if [ "${WITH_SDF_HASH:-0}" = "1" ]; then
    if changed "$DATA/conformers.sdf" "$BASE_sdf"; then note "CHANGED   conformers.sdf"
    else note "unchanged conformers.sdf"; fi
  fi
fi

say "1/3  Code, results, figures, manuscripts -> git"
cd "$PROJ" || exit 1
if [ -n "$(git status --porcelain)" ]; then
  bad "Uncommitted work in $PROJ - commit it before syncing:"
  git status --short | sed 's/^/        /'
else
  note "Working tree clean"
fi
ahead="$(git rev-list --count origin/main..HEAD 2>/dev/null || echo '?')"
note "Commits not yet on GitHub: $ahead"
if [ "$APPLY" = "1" ]; then
  if [ "$problems" != "0" ]; then
    bad "Refusing to transfer while the problems above are unresolved."
    exit 1
  fi
  git push origin main || { bad "git push failed"; exit 1; }
  ssh "$REMOTE" "cd $RHOME && git pull --ff-only origin main" || bad "git pull on Iridis failed"
else
  note "[dry run] would: git push origin main, then git pull --ff-only on Iridis"
fi

say "2/3  data/ and logs/ -> rsync (gitignored, so git cannot carry them)"
# No --delete: a file missing locally is far more likely to be an incomplete SSD copy
# than a deliberate deletion. Prune on the cluster by hand if you really mean to.
RS=(rsync -avh --progress --partial --itemize-changes)
for sub in data logs; do
  [ -d "$PROJ/$sub" ] || { note "no $sub/ on the SSD - skipping"; continue; }
  if [ "$APPLY" = "1" ]; then
    "${RS[@]}" "$PROJ/$sub/" "$REMOTE:$RHOME/$sub/" || bad "rsync of $sub/ failed"
  else
    note "[dry run] $sub/:"
    "${RS[@]}" --dry-run "$PROJ/$sub/" "$REMOTE:$RHOME/$sub/" 2>&1 | sed 's/^/        /' | tail -25
  fi
done

say "3/3  Databases and derived data -> incoming/, never over the live file"
db_pending=0
sent_any=0
for spec in "lnp.db:$BASE_lnp_db" "lnp_phase0.db:$BASE_phase0" \
            "lnp_3d_targets.tsv:$BASE_targets" "lipid_sources.csv:$BASE_sources"; do
  f="${spec%%:*}"; want="${spec##*:}"
  [ -f "$DATA/$f" ] || continue
  if ! changed "$DATA/$f" "$want"; then
    note "$f unchanged - nothing to send"
    continue
  fi
  sent_any=1
  case "$f" in *.db) db_pending=1 ;; esac
  if [ "$APPLY" = "1" ]; then
    ssh "$REMOTE" "mkdir -p $RDATA/incoming"
    # Back up the cluster's copy before anything else touches it.
    ssh "$REMOTE" "cp -n $RDATA/$f $RDATA/incoming/$f.cluster-pre-sync-$STAMP 2>/dev/null || true"
    rsync -avh --progress --partial "$DATA/$f" "$REMOTE:$RDATA/incoming/$f.from-ssd-$STAMP" \
      || bad "upload of $f failed"
    note "Uploaded to $RDATA/incoming/$f.from-ssd-$STAMP"
  else
    note "[dry run] would upload $f to $RDATA/incoming/$f.from-ssd-$STAMP"
  fi
done
if [ "$sent_any" = "0" ]; then
  note "Nothing to send - every tracked data file still matches the cluster baseline."
fi

if [ -f "$DATA/conformers.sdf" ] && [ "${WITH_SDF_HASH:-0}" = "1" ] \
   && changed "$DATA/conformers.sdf" "$BASE_sdf"; then
  say "Conformer store changed"
  note "conformers.sdf differs from the cluster copy. Do NOT re-upload 9.8 GB."
  note "If you generated new conformers, copy only the new loose .mol files up and fold"
  note "them in on Iridis with a SINGLE process:"
  note "    conformer_store.py append --delete <staging-dir>"
  note "Appending from more than one process at once corrupts the index - it has no locking."
fi

say "Summary"
if [ "$APPLY" != "1" ]; then
  note "DRY RUN - nothing was transferred."
  note "Re-run with APPLY=1 once the plan above looks right:"
  note "    APPLY=1 $0 $SSD"
elif [ "$problems" = "0" ]; then
  note "Transfer complete."
else
  note "Transfer finished WITH PROBLEMS - re-read the !! lines above."
fi

if [ "$db_pending" = "1" ]; then
  cat <<EOF

  A database was uploaded but is NOT live. Promote it deliberately, on Iridis:

    cd $RDATA
    sqlite3 "file:incoming/lnp.db.from-ssd-$STAMP?mode=ro" \\
      "select count(*) from formulations; select count(*) from lipids;"
    # Sanity-check those counts are >= what you expect, THEN:
    mv lnp.db lnp.db.superseded-$STAMP
    mv incoming/lnp.db.from-ssd-$STAMP lnp.db

  Check for a stale -wal first: if lnp.db-wal is non-empty, the old database had
  uncommitted work. Checkpoint it before replacing anything.
EOF
fi

[ "$problems" = "0" ]
