#!/usr/bin/env bash
# Wait out the URS 10-minute lockout, test auth ONCE, then run the full pipeline.
# Does NOT retry auth on failure (avoids re-triggering the lockout).
set -uo pipefail
export KMP_DUPLICATE_LIB_OK=TRUE OMP_NUM_THREADS=1
source ~/miniconda3/etc/profile.d/conda.sh
conda activate melissa_viz
cd /Users/priyankashukla/Documents/miscellaneous/india_floods_2023/scripts

echo "===== WAIT OUT LOCKOUT $(date) ====="
echo "sleeping 660s (11 min) to clear the URS 10-minute lockout..."
sleep 660

echo "===== AUTH TEST (single attempt) $(date) ====="
python - <<'PY'
import sys, earthaccess, config as C
try:
    earthaccess.login(strategy="netrc")
    r = earthaccess.search_data(short_name=C.MERRA_SHORT, version=C.MERRA_VER,
                                temporal=("2023-07-05", "2023-07-06"))
    print("granules:", len(r))
    sys.exit(0 if len(r) > 0 else 2)
except Exception as e:
    print("AUTH ERROR:", e)
    sys.exit(3)
PY
rc=$?
if [ "$rc" -ne 0 ]; then
  echo "AUTH STILL FAILING (rc=$rc) — stopping, NOT retrying. Fix the password and re-run run_all.sh."
  exit 1
fi

echo "===== AUTH OK — RUNNING FULL PIPELINE $(date) ====="
bash run_all.sh
echo "===== wait_and_run DONE $(date) ====="
