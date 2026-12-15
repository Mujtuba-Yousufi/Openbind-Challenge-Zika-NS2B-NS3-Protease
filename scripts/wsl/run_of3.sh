#!/bin/bash
# Run OpenBind-0 inference.
#   $1 = query json stem, $2 = output dir name, $3 = diffusion samples (default 5)
# No inner '&': the caller holds this process open (nohup'd WSL jobs die when
# wsl.exe tears down the session).
#
# ⛔⛔ Do NOT pass --num-model-seeds: it draws that many RANDOM seeds and
# overrides the configured `seeds: [42]`, while experiment_config.json still
# records seeds=[42]. The only honest witness is the seed_* output directory
# name, which this script asserts. Getting this wrong silently turned a
# one-knob comparison into a two-knob one, and the random seed alone moved the
# oracle by 2 of 15.
set -u
STEM="$1"
OUTNAME="$2"
NSAMP="${3:-5}"
W=$HOME/of3_work
MB=$HOME/.local/bin/micromamba
WANT_SEED=42

ST="$W/$OUTNAME.status"
LOG="$W/$OUTNAME.log"
: > "$ST"
echo "start $(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$ST"
echo "query $W/queries_$STEM.json" >> "$ST"
echo "n_diffusion_samples=$NSAMP" >> "$ST"

"$MB" run -n of3 run_openfold predict \
  --query-json "$W/queries_$STEM.json" \
  --inference-ckpt-path "$W/ckpt/of3-ob-2025-06-30-174k.pt" \
  --num-diffusion-samples "$NSAMP" \
  --runner-yaml "$W/${RUNNER:-runner.yml}" \
  --output-dir "$W/$OUTNAME" \
  --use-msa-server false \
  > "$LOG" 2>&1
echo "EXIT=$?" >> "$ST"

# ⛔ exit 0 means nothing here: OpenFold3 skips failing queries and returns 0.
NQ=$(python3 -c "import json;print(len(json.load(open('$W/queries_$STEM.json'))['queries']))")
N=$(find "$W/$OUTNAME" -name "*_model.pdb" 2>/dev/null | wc -l)
D=$(find "$W/$OUTNAME" -mindepth 1 -maxdepth 1 -type d | wc -l)
echo "n_queries_in=$NQ" >> "$ST"
echo "n_model_pdb=$N" >> "$ST"
echo "n_query_dirs=$D" >> "$ST"
echo "expected_pdb=$((NQ * NSAMP))" >> "$ST"
if [ "$N" -ne "$((NQ * NSAMP))" ]; then
  echo "COUNT_ASSERT=FAIL got $N wanted $((NQ * NSAMP))" >> "$ST"
else
  echo "COUNT_ASSERT=OK" >> "$ST"
fi

SEEDS=$(find "$W/$OUTNAME" -mindepth 2 -maxdepth 2 -type d -name "seed_*" \
          | sed "s|.*/||" | sort -u | tr "\n" " ")
echo "seed_dirs=$SEEDS" >> "$ST"
if [ "$SEEDS" != "seed_$WANT_SEED " ]; then
  echo "SEED_ASSERT=FAIL wanted 'seed_$WANT_SEED ' got '$SEEDS'" >> "$ST"
else
  echo "SEED_ASSERT=OK" >> "$ST"
fi
echo "end $(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$ST"
cat "$ST"
