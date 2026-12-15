#!/bin/bash
set -u
SCORE="${1:-vinardo}"
OUT="cfx/min_${SCORE}"
mkdir -p "$OUT"
export PATH="$HOME/.local/share/mamba/envs/dock/bin:$PATH"
n=0
for p in cfx/lig/*_s[0-4].sdf; do
  b=$(basename "$p" .sdf)
  entry="${b%%_*}"
  smina -r "cfx/rec/$entry.pdb" -l "$p" --minimize --scoring "$SCORE" \
        -o "$OUT/$b.sdf" --cpu 1 >/dev/null 2>>"$OUT/err.log" || echo "FAIL $b" >>"$OUT/err.log"
  n=$((n+1))
done
echo "ran $n, outputs $(ls "$OUT" | grep -c '\.sdf$')"
