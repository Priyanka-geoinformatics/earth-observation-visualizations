#!/bin/bash
# Download GPM IMERG Late-run half-hourly granules listed in data/imerg/urls.txt
# Resumable: skips files already present and >1MB. Uses ~/.netrc Earthdata auth.
set -u
CK=/tmp/urs_cookies
OUT="/Users/priyankashukla/Documents/miscellaneous/melissa_nasa_viz/data/imerg"
LIST="$OUT/urls.txt"
mkdir -p "$OUT"

ok=0; skip=0; fail=0
while IFS= read -r url; do
  [ -z "$url" ] && continue
  fn=$(basename "$url")
  dest="$OUT/$fn"
  if [ -f "$dest" ] && [ "$(stat -f%z "$dest")" -gt 1000000 ]; then
    skip=$((skip+1)); continue
  fi
  curl -s -n -L -c "$CK" -b "$CK" --max-time 180 -o "$dest" "$url"
  if [ -f "$dest" ] && [ "$(stat -f%z "$dest")" -gt 1000000 ]; then
    ok=$((ok+1))
  else
    fail=$((fail+1)); echo "FAIL $fn"; rm -f "$dest"
  fi
done < "$LIST"
echo "DONE ok=$ok skip=$skip fail=$fail  total_HDF5=$(ls "$OUT" | grep -c HDF5)"
