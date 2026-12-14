#!/bin/bash
#SBATCH --job-name=lnp_db_backup
#SBATCH --output=logs/lnp_db_backup_%j.out
#SBATCH --error=logs/lnp_db_backup_%j.err
#SBATCH --partition=amd_serial,amd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#
# First real backup of the live database.
#
# Every earlier attempt failed: `cp` within /scratch died with "Disk quota
# exceeded" because scratch is over its inode limit, and there was nowhere
# else with room. /home now has it (85 of 110 GB, plus the ~9.7 GB this job
# waits for), so a ~1.03 GB copy fits at roughly 96/110.
#
# Submitted with --dependency=afterok on the conformer build, so it runs only
# if that job succeeded -- which also means it will not compete with it for
# home space.
#
# Uses `sqlite3 .backup` rather than `cp`. The database is on scratch in
# `delete` journal mode and cannot currently be written at all, so a plain cp
# would in fact be consistent -- but .backup takes a read lock and copies page
# by page, so it stays correct even if scratch becomes writable mid-copy. It
# costs nothing to be right by construction instead of by circumstance.

set -euo pipefail

mkdir -p logs /home/em3g20/lnp_data_staging

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

DB=/scratch/em3g20/lnp_data/lnp.db
DEST=/home/em3g20/lnp_data_staging/lnp.db.backup-$(date +%Y%m%dT%H%M%S)

echo "host     : $(hostname)"
echo "started  : $(date)"
echo "python3  : $(which python3)"
echo "source   : $DB"
echo "dest     : $DEST"
df -h /home | tail -1
echo

python3 - "$DB" "$DEST" <<'PYEOF'
import sqlite3, sys, os
src, dest = sys.argv[1], sys.argv[2]
print("source size: %.2f GB" % (os.path.getsize(src) / 1e9), flush=True)

s = sqlite3.connect("file:%s?mode=ro" % src, uri=True)
d = sqlite3.connect(dest)
done = [0]
def progress(status, remaining, total):
    if total and (remaining == 0 or remaining * 100 // total != done[0]):
        done[0] = remaining * 100 // total
        print("  %d/%d pages remaining" % (remaining, total), flush=True)
s.backup(d, pages=20000, progress=progress)

# This environment's SQLite creates new databases in WAL mode, which leaves
# -wal and -shm sidecar files beside the backup. A backup that depends on
# sidecars is a backup you can separate from its own data by moving one file,
# so fold them in and convert to a single self-contained file.
d.execute("PRAGMA wal_checkpoint(TRUNCATE)")
d.execute("PRAGMA journal_mode=delete")
d.close(); s.close()
for side in (dest + "-wal", dest + "-shm"):
    if os.path.exists(side):
        os.remove(side)
        print("removed sidecar:", os.path.basename(side))
print("copied: %.2f GB" % (os.path.getsize(dest) / 1e9))

# Verify the copy independently -- a backup nobody checked is a guess.
v = sqlite3.connect("file:%s?mode=ro" % dest, uri=True)
print("integrity_check:", v.execute("PRAGMA quick_check").fetchone()[0])
o = sqlite3.connect("file:%s?immutable=1" % src, uri=True)
bad = []
for (t,) in o.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name"):
    a = o.execute('SELECT COUNT(*) FROM "%s"' % t).fetchone()[0]
    b = v.execute('SELECT COUNT(*) FROM "%s"' % t).fetchone()[0]
    flag = "" if a == b else "   <-- MISMATCH"
    if a != b:
        bad.append(t)
    print("  %-34s %10d %10d%s" % (t, a, b, flag))
v.close(); o.close()
print()
if bad:
    sys.exit("BACKUP VERIFICATION FAILED: row counts differ in %s" % bad)
print("BACKUP VERIFIED: every table's row count matches the source.")
PYEOF

echo
echo "finished : $(date)"
ls -la /home/em3g20/lnp_data_staging/
