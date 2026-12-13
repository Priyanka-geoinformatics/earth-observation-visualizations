#!/usr/bin/env bash
# Full pipeline: download MERRA-2 + IMERG -> simulate particles -> parallel render -> encode.
set -euo pipefail
export KMP_DUPLICATE_LIB_OK=TRUE OMP_NUM_THREADS=1
source ~/miniconda3/etc/profile.d/conda.sh
conda activate melissa_viz
cd /Users/priyankashukla/Documents/miscellaneous/india_floods_2023/scripts

echo "===== [1/4] DOWNLOAD $(date) ====="
python download_data.py

echo "===== [2/4] SIMULATE PARTICLES $(date) ====="
python if_anim.py simulate

echo "===== [3/4] RENDER $(date) ====="
rm -f ../frames/seq/*.png
NFRAMES=$(python -c "import config as C; print(C.NFRAMES)")
WORKERS=5
CHUNK=$(( (NFRAMES + WORKERS - 1) / WORKERS ))
echo "NFRAMES=$NFRAMES  WORKERS=$WORKERS  CHUNK=$CHUNK"
pids=()
for ((w=0; w<WORKERS; w++)); do
  A=$(( w * CHUNK )); B=$(( (w+1) * CHUNK ))
  [ "$A" -ge "$NFRAMES" ] && break
  [ "$B" -gt "$NFRAMES" ] && B=$NFRAMES
  python if_anim.py render "$A" "$B" > "../render_${w}.log" 2>&1 &
  pids+=($!)
done
fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
[ "$fail" -eq 1 ] && { echo "RENDER FAILED — see render_*.log"; exit 1; }
echo "rendered $(ls ../frames/seq/*.png | wc -l) frames"

echo "===== [4/4] ENCODE $(date) ====="
bash encode.sh
echo "===== ALL DONE $(date) ====="
