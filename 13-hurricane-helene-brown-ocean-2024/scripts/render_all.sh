#!/bin/zsh
cd /Users/priyankashukla/Documents/miscellaneous/brown_ocean_helene
PY=~/miniconda3/envs/melissa_viz/bin/python
N=1980; STEP=150
starts=()
a=0; while [ $a -lt $N ]; do starts+=$a; a=$((a+STEP)); done
printf '%s\n' "${starts[@]}" | xargs -P 8 -I{} sh -c '
  a={}; b=$((a+150)); [ $b -gt 1980 ] && b=1980
  '"$PY"' -I scripts/bo_anim.py render $a $b >/dev/null 2>&1
  echo "chunk $a-$b done"
'
echo "ALL FRAMES DONE: $(ls frames/seq/*.png | wc -l) frames"
