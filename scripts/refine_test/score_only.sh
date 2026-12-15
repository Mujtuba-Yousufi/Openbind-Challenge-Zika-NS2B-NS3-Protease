#!/bin/bash
set -u
SCORE="${1:-vinardo}"
OUT="start_${SCORE}.txt"
export PATH="$HOME/.local/share/mamba/envs/dock/bin:$PATH"
: >| "$OUT"
for p in probe/*_d*.sdf; do
  b=$(basename "$p" .sdf); entry="${b%%_d*}"
  v=$(smina -r "rec/$entry.pdb" -l "$p" --score_only --scoring "$SCORE" 2>/dev/null \
      | awk '/^Affinity:/{print $2; exit}')
  echo "$b ${v:-NA}" >> "$OUT"
done
echo "scored $(wc -l < "$OUT") probes"
