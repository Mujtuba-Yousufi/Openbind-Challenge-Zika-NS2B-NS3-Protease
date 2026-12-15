#!/bin/bash
set -u
SCORE="${1:-vinardo}"
OUT="cf/min_${SCORE}"
mkdir -p "$OUT"
export PATH="$HOME/.local/share/mamba/envs/dock/bin:$PATH"
: >| "cf/start_${SCORE}.txt"
n=0
for p in cf/lig/*_s[0-4].sdf; do
  b=$(basename "$p" .sdf)
  o="$OUT/$b.sdf"
  v=$(smina -r "cf/rec/$b.pdb" -l "$p" --score_only --scoring "$SCORE" 2>/dev/null \
      | awk '/^Affinity:/{print $2; exit}')
  echo "$b ${v:-NA}" >> "cf/start_${SCORE}.txt"
  smina -r "cf/rec/$b.pdb" -l "$p" --minimize --scoring "$SCORE" \
        -o "$o" --cpu 1 >/dev/null 2>>"$OUT/err.log" || echo "FAIL $b" >>"$OUT/err.log"
  n=$((n+1))
done
echo "ran $n, outputs $(ls "$OUT" | grep -c '\.sdf$')"
