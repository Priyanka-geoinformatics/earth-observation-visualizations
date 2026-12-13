#!/usr/bin/env bash
# Render the side-by-side split variant (reuses existing sim + data) + encode.
set -euo pipefail
export KMP_DUPLICATE_LIB_OK=TRUE OMP_NUM_THREADS=1
source ~/miniconda3/etc/profile.d/conda.sh
conda activate melissa_viz
cd /Users/priyankashukla/Documents/miscellaneous/europe_heatwave_2026/scripts

echo "===== SPLIT RENDER $(date) ====="
rm -f ../frames/split/*.png
NSPLIT=$(python -c "import eh_split; print(eh_split.NSPLIT)")
WORKERS=5
CHUNK=$(( (NSPLIT + WORKERS - 1) / WORKERS ))
echo "NSPLIT=$NSPLIT  WORKERS=$WORKERS  CHUNK=$CHUNK"
pids=()
for ((w=0; w<WORKERS; w++)); do
  A=$(( w * CHUNK )); B=$(( (w+1) * CHUNK ))
  [ "$A" -ge "$NSPLIT" ] && break
  [ "$B" -gt "$NSPLIT" ] && B=$NSPLIT
  python eh_split.py "$A" "$B" > "../split_${w}.log" 2>&1 &
  pids+=($!)
done
fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
[ "$fail" -eq 1 ] && { echo "SPLIT RENDER FAILED — see split_*.log"; exit 1; }
echo "rendered $(ls ../frames/split/*.png | wc -l) frames"

echo "===== ENCODE $(date) ====="
BR="$(python -c 'import config as C; print(C.BITRATE)')"
ffmpeg -y -framerate 30 -i ../frames/split/frame_%05d.png \
  -c:v h264_videotoolbox -b:v "$BR" -pix_fmt yuv420p -color_range tv \
  ../output/europe_heatwave_2026_split.mp4
echo "WROTE ../output/europe_heatwave_2026_split.mp4"
echo "===== ALL DONE $(date) ====="
