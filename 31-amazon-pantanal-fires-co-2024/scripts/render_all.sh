#!/bin/zsh
set -e
cd "$(dirname "$0")/.."
PY=~/miniconda3/envs/melissa_viz/bin/python
FF=~/miniconda3/envs/melissa_viz/bin/ffmpeg
NFRAMES=${1:-1308}; CHUNK=${2:-120}; OUTNAME=${3:-event}
mkdir -p frames output
start=0
while [ $start -lt $NFRAMES ]; do
  echo "=== chunk start=$start ==="
  $PY -I -u scripts/render_event.py --nframes $NFRAMES --start $start --count $CHUNK --framedir frames
  start=$((start + CHUNK))
done
$FF -y -framerate 30 -i "frames/f%04d.png" -c:v h264_videotoolbox -b:v 12M -pix_fmt yuv420p "output/${OUTNAME}_1080p30.mp4"
echo "DONE -> output/${OUTNAME}_1080p30.mp4"
