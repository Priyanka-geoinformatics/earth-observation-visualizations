#!/bin/zsh
# Render all PM2.5 frames in chunks (fresh process per chunk), then encode 1080p30.
set -e
cd "$(dirname "$0")/.."
PY=~/miniconda3/envs/melissa_viz/bin/python
FF=~/miniconda3/envs/melissa_viz/bin/ffmpeg
NFRAMES=${1:-1308}; CHUNK=${2:-120}; FRAMEDIR=frames
mkdir -p "$FRAMEDIR" output
start=0
while [ $start -lt $NFRAMES ]; do
  echo "=== chunk start=$start count=$CHUNK ==="
  $PY -I -u scripts/render_globe_pm25.py --nframes $NFRAMES --start $start --count $CHUNK --framedir "$FRAMEDIR"
  start=$((start + CHUNK))
done
echo "=== encoding ==="
$FF -y -framerate 30 -i "$FRAMEDIR/f%04d.png" \
  -c:v h264_videotoolbox -b:v 12M -pix_fmt yuv420p \
  output/asia_aq_2024_pm25_1080p30.mp4
echo "DONE -> output/asia_aq_2024_pm25_1080p30.mp4"
