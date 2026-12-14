#!/usr/bin/env bash
# Verify an SSD copy of the LNP data against the cluster originals.
# RUN THIS ON YOUR LAPTOP:  ./verify_ssd.sh /Volumes/Elements
#
# Checksums recorded 2026-12-14 from /scratch/em3g20/lnp_data and
# /home/em3g20/lnp_data_staging on Iridis.
#
# By default it checks sizes for everything and hashes the small/medium files.
# Add WITH_SDF_HASH=1 to also hash the 9.8 GB conformer store (~1-2 min).

set -uo pipefail

SSD="${1:?usage: $0 /path/to/ssd/mountpoint}"
D="$SSD/lnp/lnp_data"
fail=0

# Portable helpers: macOS vs GNU coreutils.
if command -v sha256sum >/dev/null 2>&1; then
  hash_of() { sha256sum "$1" | awk '{print $1}'; }
else
  hash_of() { shasum -a 256 "$1" | awk '{print $1}'; }
fi
if stat -f%z . >/dev/null 2>&1; then
  size_of() { stat -f%z "$1"; }          # BSD / macOS
else
  size_of() { stat -c%s "$1"; }          # GNU / Linux
fi

check_size() {
  local path="$1" want="$2" label="$3" got
  if [ ! -f "$path" ]; then
    printf 'MISSING  %s\n' "$label"; fail=1; return
  fi
  got=$(size_of "$path")
  if [ "$got" = "$want" ]; then
    printf 'size OK  %s\n' "$label"
  else
    printf 'SIZE BAD %s (expected %s bytes, got %s)\n' "$label" "$want" "$got"; fail=1
  fi
}

check_hash() {
  local path="$1" want="$2" label="$3" got
  [ -f "$path" ] || { printf 'MISSING  %s\n' "$label"; fail=1; return; }
  printf '  hashing %s ... ' "$label"
  got=$(hash_of "$path")
  if [ "$got" = "$want" ]; then
    printf 'hash OK\n'
  else
    printf '\nHASH BAD %s\n  expected %s\n  got      %s\n' "$label" "$want" "$got"; fail=1
  fi
}

echo "=== Sizes ==="
check_size "$D/lnp.db"              1034416128 "lnp.db"
check_size "$D/lnp_phase0.db"       1104703488 "lnp_phase0.db"
check_size "$D/lnp_3d_targets.tsv"    85370610 "lnp_3d_targets.tsv"
check_size "$D/lipid_sources.csv"         5024 "lipid_sources.csv"
check_size "$D/conformers.sdf"      9800945378 "conformers.sdf"
check_size "$D/conformers.sdf.idx"    18300210 "conformers.sdf.idx"

echo
echo "=== Checksums ==="
check_hash "$D/lnp.db"              28e8209ad2237be503c9dabf3092732a611c2525d5534bd65f970e4dce22bfcd "lnp.db"
check_hash "$D/lnp_phase0.db"       26a147698bf3343b534ac71304eb451f7339391181357d884ea7a9465cb02dd4 "lnp_phase0.db"
check_hash "$D/lnp_3d_targets.tsv"  3cd7e4aca1b12b4dfb8f0f9a6fc3c3520535a01120f705919e4b29e5bc23d7eb "lnp_3d_targets.tsv"
check_hash "$D/lipid_sources.csv"   481fbcc76565d573ffded67581df23e1bf2a8d5abbbe0e2b013c5832965a2a46 "lipid_sources.csv"
check_hash "$D/conformers.sdf.idx"  eb1ce6c39f07e7a9aa18afeed6318b8be5196efc47e9ab18d9794dfaf4514371 "conformers.sdf.idx"
if [ "${WITH_SDF_HASH:-0}" = "1" ]; then
  check_hash "$D/conformers.sdf"    8bf6ec61358438ae61686acb47eb44bd9f5cefd21b8d316341c7855f7463ab27 "conformers.sdf"
else
  echo "  conformers.sdf hash skipped (re-run with WITH_SDF_HASH=1 to include it)"
fi

echo
echo "=== Database row counts ==="
if command -v sqlite3 >/dev/null 2>&1 && [ -f "$D/lnp.db" ]; then
  expected="source_datasets|47
formulations|36604
experiments|39562
physicochemical_measurements|2647
lipids|619317
lipid_structure_files|663249
publications|416"
  got=$(sqlite3 "file:$D/lnp.db?mode=ro" \
    "select 'source_datasets', count(*) from source_datasets
     union all select 'formulations', count(*) from formulations
     union all select 'experiments', count(*) from experiments
     union all select 'physicochemical_measurements', count(*) from physicochemical_measurements
     union all select 'lipids', count(*) from lipids
     union all select 'lipid_structure_files', count(*) from lipid_structure_files
     union all select 'publications', count(*) from publications;" 2>&1)
  if [ "$got" = "$expected" ]; then
    echo "$got"
    echo "row counts OK"
  else
    echo "ROW COUNTS DIFFER"
    diff <(echo "$expected") <(echo "$got") || true
    fail=1
  fi
else
  echo "  sqlite3 not available or lnp.db missing - skipped"
fi

echo
echo "=== Project tree ==="
for f in DATA_MANIFEST.md conformer_store.py lnp_schema.sql run.sh; do
  if [ -f "$SSD/lnp/project/$f" ]; then printf 'present  %s\n' "$f"
  else printf 'MISSING  project/%s\n' "$f"; fail=1; fi
done
if [ -d "$SSD/lnp/project/.git" ]; then echo "present  .git (repo history)"
else echo "MISSING  project/.git"; fail=1; fi

echo
if [ "$fail" = "0" ]; then
  echo "ALL CHECKS PASSED - the SSD copy matches the cluster originals."
else
  echo "SOME CHECKS FAILED - re-run fetch_to_ssd.sh; rsync will repair only what is wrong."
  exit 1
fi
