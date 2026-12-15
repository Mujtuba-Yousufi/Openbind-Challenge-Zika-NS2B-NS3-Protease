#!/bin/bash
# Run one arm of the constraint probe through protenix_base_constraint_v0.5.0.
#   bash px_constraint_run.sh <input_json_wsl_path> <out_dir> [samples] [seed]
# Everything but the constraint block is fixed across arms. Prints counts and
# the number of "#pocket:" lines, because the engine exits 0 on skipped or
# silently-unconstrained queries.
set -u
IN="${1:?usage: px_constraint_run.sh <input.json> <out_dir> [samples] [seed]}"
OUT="${2:?}"
SAMPLES="${3:-5}"
SEED="${4:-42}"
PX=$HOME/.local/share/mamba/envs/px/bin/protenix
MODEL=protenix_base_constraint_v0.5.0
mkdir -p "$OUT"
LOG="$OUT/run.log"
T0=$(date +%s)
"$PX" pred -i "$IN" -o "$OUT" -e "$SAMPLES" -s "$SEED" --model_name "$MODEL" > "$LOG" 2>&1
RC=$?
NJ=$(python3 -c "import json,sys;print(len(json.load(open(sys.argv[1]))))" "$IN")
NDIR=$(ls "$OUT" | grep -v run.log | grep -v summary.txt | wc -l)
NCIF=$(find "$OUT" -name '*.cif' | wc -l)
NPOCK=$(grep -o 'Loaded constraint feature.*#pocket:[0-9]*' "$LOG" | grep -o '#pocket:[0-9]*' | grep -vc '#pocket:0')
NPOCK0=$(grep -o 'Loaded constraint feature.*#pocket:[0-9]*' "$LOG" | grep -o '#pocket:[0-9]*' | grep -c '#pocket:0$')
{
  echo "MODEL=$MODEL SAMPLES=$SAMPLES SEED=$SEED IN=$IN"
  echo "EXIT=$RC  SEC=$(( $(date +%s) - T0 ))"
  echo "JOBS=$NJ  DIRS=$NDIR  CIF=$NCIF (expect $((NJ*SAMPLES)))  QUERIES_WITH_POCKET=$NPOCK QUERIES_POCKET0=$NPOCK0"
  echo "--- errors ---"
  grep -i "error\|traceback\|exception\|skip" "$LOG" | sort -u | head -15
} | tee "$OUT/summary.txt"
