#!/bin/bash
# Run the 400 blinded queries through Protenix at ONE model seed.
#
# Mirrors the scored production run exactly -- same checkpoint, same input
# JSONs (hence the same cached a3m alignments), same 10 samples per query,
# same 4 x 100 chunking -- with a single knob: the seed.
#
# The scored entry used seed 42. The multi-seed arm adds a second seed into a
# SEPARATE output tree, so the pool the live archive was built from is never
# touched.
#
#   bash px_run_seed.sh 101 $HOME/px_work/out400s2
#
# Writes stage2b_<chunk>.log per chunk and stage2b_summary.txt, and asserts in
# that summary that every seed directory carries the seed asked for -- an
# OpenFold3 trap (--num-model-seeds randomises) that Protenix does not share,
# but the check is free and these engines exit 0 on skipped queries.
set -u

SEED="${1:?usage: px_run_seed.sh <seed> <out_dir>}"
OUT="${2:?usage: px_run_seed.sh <seed> <out_dir>}"

PX=$HOME/.local/share/mamba/envs/px/bin/protenix
WORK=$HOME/px_work
MODEL=protenix_base_20250630_v1.0.0
SAMPLES=10
SUM="$WORK/stage2b_summary.txt"

mkdir -p "$OUT"
{
  echo "SEED=$SEED SAMPLES=$SAMPLES MODEL=$MODEL"
  echo "OUT=$OUT"
  echo "STARTED=$(date -u '+%Y-%m-%d %H:%M:%S UTC')"
} > "$SUM"

T0=$(date +%s)
for i in 00 01 02 03; do
  S=$(date +%s)
  "$PX" pred \
      -i "$WORK/inputs/px_blinded$i.json" \
      -o "$OUT" \
      -e "$SAMPLES" \
      -s "$SEED" \
      --model_name "$MODEL" \
      > "$WORK/stage2b_$i.log" 2>&1
  RC=$?
  NCIF=$(find "$OUT" -name '*.cif' | wc -l)
  echo "CHUNK_${i}_EXIT=$RC SEC=$(( $(date +%s) - S )) CIF=$NCIF" >> "$SUM"
done

NDIR=$(ls "$OUT" | wc -l)
NCIF=$(find "$OUT" -name '*.cif' | wc -l)
NSEED=$(find "$OUT" -maxdepth 2 -type d -name "seed_$SEED" | wc -l)
NOTHER=$(find "$OUT" -maxdepth 2 -type d -name 'seed_*' ! -name "seed_$SEED" | wc -l)
{
  echo "WALL_SEC=$(( $(date +%s) - T0 ))"
  echo "N_DIRS=$NDIR          (expect 400)"
  echo "N_CIF=$NCIF           (expect 4000)"
  echo "N_SEEDDIR_$SEED=$NSEED (expect 400)"
  echo "N_SEEDDIR_OTHER=$NOTHER (expect 0 -- a nonzero value means the seed moved)"
  echo "FINISHED=$(date -u '+%Y-%m-%d %H:%M:%S UTC')"
  echo "--- queries with the wrong sample count ---"
} >> "$SUM"
for d in "$OUT"/*/; do
  n=$(find "$d" -name '*.cif' | wc -l)
  [ "$n" -ne "$SAMPLES" ] && echo "$(basename "$d") $n" >> "$SUM"
done
echo "--- errors ---" >> "$SUM"
grep -ih "error\|traceback\|exception" "$WORK"/stage2b_0*.log | sort -u | head -20 >> "$SUM"
echo STAGE2B_DONE >> "$SUM"
