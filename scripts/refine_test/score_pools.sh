#!/bin/bash
set -u
export PATH="$HOME/.local/share/mamba/envs/dock/bin:$PATH"
: >| cfx/score_own.txt
: >| cfx/score_fixed.txt
for p in cfx/lig/*_s[0-4].sdf; do
  b=$(basename "$p" .sdf); entry="${b%%_*}"
  a=$(smina -r "cfx/rec/$entry.pdb" -l "$p" --score_only --scoring vinardo 2>/dev/null \
      | awk '/^Affinity:/{print $2; exit}')
  f=$(smina -r cfx/rec/FIXED.pdb -l "$p" --score_only --scoring vinardo 2>/dev/null \
      | awk '/^Affinity:/{print $2; exit}')
  echo "$b ${a:-NA}" >> cfx/score_own.txt
  echo "$b ${f:-NA}" >> cfx/score_fixed.txt
done
echo "own $(wc -l < cfx/score_own.txt)  fixed $(wc -l < cfx/score_fixed.txt)"
