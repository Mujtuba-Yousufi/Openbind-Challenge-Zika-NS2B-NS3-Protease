#!/bin/bash
# Local minimisation of every probe against its own crystal receptor.
set -u
SCORE="${1:-vina}"
OUTDIR="min_${SCORE}"
mkdir -p "$OUTDIR"
export PATH="$HOME/.local/share/mamba/envs/dock/bin:$PATH"
n=0; fail=0
for p in probe/*_d*.sdf; do
  b=$(basename "$p" .sdf)
  entry="${b%%_d*}"
  o="$OUTDIR/$b.sdf"
  [ -s "$o" ] && continue
  if ! smina -r "rec/$entry.pdb" -l "$p" --minimize --scoring "$SCORE" \
       -o "$o" --cpu 1 >/dev/null 2>>"$OUTDIR/err.log"; then
    fail=$((fail+1)); echo "FAIL $b" >> "$OUTDIR/err.log"
  fi
  n=$((n+1))
done
echo "ran $n, failed $fail, outputs $(ls "$OUTDIR" | grep -c '\.sdf$')"
