#!/bin/bash
set -u
D="$1"
export PATH="$HOME/.local/share/mamba/envs/dock/bin:$PATH"
: >| "$D/start_vinardo.txt"
for p in "$D"/lig/*_s[0-4].sdf; do
  b=$(basename "$p" .sdf)
  v=$(smina -r "$D/rec/$b.pdb" -l "$p" --score_only --scoring vinardo 2>/dev/null \
      | awk '/^Affinity:/{print $2; exit}')
  echo "$b ${v:-NA}" >> "$D/start_vinardo.txt"
done
echo "scored $(wc -l < "$D/start_vinardo.txt") poses in $D"
