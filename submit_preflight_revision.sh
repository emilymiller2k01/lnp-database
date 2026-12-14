#!/bin/bash
# submit_preflight_revision.sh -- exercise the revision code paths cheaply.
#
# The sweep and the graph job are hours of queue time each. Everything they
# depend on that is new -- the count and physicochemical feature blocks, the
# representation plumbing, the collision diagnostic -- is checked here on a
# few hundred rows first, so a typo costs five minutes rather than a night.

#SBATCH --job-name=lnp_preflight
#SBATCH --output=logs/lnp_preflight_%j.out
#SBATCH --error=logs/lnp_preflight_%j.err
#SBATCH --partition=amd_serial,amd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:40:00

set -euo pipefail
mkdir -p logs results/representation

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"

cd /iridisfs/home/em3g20/lnp
echo "host: $(hostname)"

python3 - <<'PYCHECK'
import numpy as np
from lnp_bench import data, features, physchem

frozen = data.verify()
print(f"[ok] hash guard   {frozen.db_sha256[:16]}...")

df = data.load(endpoint_classes=("reporter_luminescence",)).head(400)
for name in features.REPRESENTATIONS:
    cfg = features.representation(name)
    fitted = features.fit(df, cfg)
    X, names = features.build(df, cfg, fitted)
    assert X.shape[0] == len(df) and X.shape[1] == len(names)
    assert np.isfinite(X).all(), f"{name} produced non-finite features"
    print(f"[ok] {name:26s} {X.shape}")

# the point of the physicochemical block: homologues must separate
a = physchem.descriptors_for("CCCCCCCCCCCCN(C)CCO")       # C12
b = physchem.descriptors_for("CCCCCCCCCCCCCCCCCCN(C)CCO") # C18
d = {n: (x, y) for n, x, y in zip(physchem.PHYSCHEM_NAMES, a, b) if x != y}
assert "pc_tail_len_max" in d, "tail length does not separate C12 from C18"
print(f"[ok] physchem separates homologues on {len(d)} of "
      f"{len(physchem.PHYSCHEM_NAMES)} descriptors "
      f"(tail_len_max {d['pc_tail_len_max'][0]:.0f} -> {d['pc_tail_len_max'][1]:.0f})")

# and the binary fingerprint must NOT, which is the claim in Section 3.5
import pandas as pd
s = pd.Series(["CCCCCCCCCCCCN(C)CCO", "CCCCCCCCCCCCCCCCCCN(C)CCO"])
bin2, _ = features._fingerprints(s, 2, 2048, False)
cnt2, _ = features._fingerprints(s, 2, 2048, True)
print(f"[{'ok' if np.array_equal(bin2[0], bin2[1]) else 'NOTE'}] "
      f"binary r=2 identical for C12 vs C18: {np.array_equal(bin2[0], bin2[1])}")
print(f"[{'ok' if not np.array_equal(cnt2[0], cnt2[1]) else 'FAIL'}] "
      f"count  r=2 separates them:          {not np.array_equal(cnt2[0], cnt2[1])}")
PYCHECK

echo; echo "=== one full experiment on the cheap split ==="
python3 -m lnp_bench.run --endpoint reporter_luminescence --model gbm \
    --split random --representation physchem \
    --out results/representation/PREFLIGHT_physchem_random.csv

echo; echo "=== collision diagnostic, two representations ==="
python3 -m analysis.task_2_1_representation_collisions \
    --representations morgan_r2_bin_2048 morgan_r2_count_2048 \
    --outdir results/representation/preflight

echo; echo "preflight done"
