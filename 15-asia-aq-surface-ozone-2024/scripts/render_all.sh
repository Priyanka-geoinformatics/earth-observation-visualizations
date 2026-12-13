#!/bin/zsh
# Render all frames in chunks (fresh process per chunk to avoid GPU state leaks),
# then encode to 1080p30 H.264 with Apple videotoolbox.
set -e
cd "$(dirname "$0")/.."
PY=~/miniconda3/envs/melissa_viz/bin/python
FF=~/miniconda3/envs/melissa_viz/bin/ffmpeg

NFRAMES=${1:-1308}
CHUNK=${2:-150}
FRAMEDIR=frames

mkdir -p "$FRAMEDIR" output
start=0
while [ $start -lt $NFRAMES ]; do
  echo "=== chunk start=$start count=$CHUNK ==="
  $PY -I -u scripts/render_globe_o3.py --nframes $NFRAMES --start $start --count $CHUNK --framedir "$FRAMEDIR"
  start=$((start + CHUNK))
done

echo "=== encoding ==="
$FF -y -framerate 30 -i "$FRAMEDIR/f%04d.png" \
  -c:v h264_videotoolbox -b:v 12M -pix_fmt yuv420p \
  output/asia_aq_2024_surface_ozone_1080p30.mp4
echo "DONE -> output/asia_aq_2024_surface_ozone_1080p30.mp4"
