#!/bin/bash
# Generate all 400 blinded compounds with OpenBind-0, in 4 chunks of 100.
# Chunked so a failure costs one chunk, not the whole 3.7 hours.
set -u
W=$HOME/of3_work
NSAMP=10
SUM="$W/of3_400.summary"
: > "$SUM"
echo "driver start $(date -u +%Y-%m-%dT%H:%M:%SZ) nsamp=$NSAMP" >> "$SUM"

for t in blinded00 blinded01 blinded02 blinded03; do
  echo "=== $t $(date -u +%H:%M:%SZ)" >> "$SUM"
  "$W/run_of3.sh" "$t" "of3_$t" "$NSAMP" >> "$SUM" 2>&1
done

echo "driver end $(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$SUM"
TOT=$(find "$W"/of3_blinded0*/ -name "*_model.pdb" 2>/dev/null | wc -l)
DIRS=$(find "$W"/of3_blinded0*/ -mindepth 1 -maxdepth 1 -type d 2>/dev/null | wc -l)
echo "TOTAL_PDB=$TOT (expect $((400 * NSAMP)))" >> "$SUM"
echo "TOTAL_QUERY_DIRS=$DIRS (expect 400)" >> "$SUM"
grep -E "ASSERT|EXIT|n_model_pdb|n_query_dirs" "$SUM" | tail -40
echo "--- totals:"
tail -2 "$SUM"
