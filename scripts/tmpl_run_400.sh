#!/bin/bash
# Run of3-ob over the blinded 400 with templates ON, matching the production
# run's knobs exactly: 10 diffusion samples, seed 42, the same 4 shards.
# ⛔ The production entry used --num-diffusion-samples 10 (of3_blinded00.status),
# so 5 here would make this a two-knob comparison.
#
# Sequential, no inner '&': the caller holds this process open, because a
# nohup'd WSL job dies when wsl.exe tears the session down.
set -u
W=$HOME/of3_work
NSAMP=10

echo "=== templates-on 400 START $(date -u +%Y-%m-%dT%H:%M:%SZ)"
df -h /home | tail -1
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || true

for S in 00 01 02 03; do
  OUT="of3_tmpl$S"
  if [ -d "$W/$OUT" ] && [ "$(find "$W/$OUT" -name '*_model.pdb' | wc -l)" -eq $((100 * NSAMP)) ]; then
    echo "--- shard $S already complete, skipping"
    continue
  fi
  rm -rf "$W/$OUT"
  echo "--- shard $S  $(date -u +%H:%M:%SZ)"
  RUNNER=runner_tmpl.yml bash "$W/run_of3.sh" "tmpl$S" "$OUT" "$NSAMP"
done

echo "=== templates-on 400 DONE $(date -u +%Y-%m-%dT%H:%M:%SZ)"
TOT=$(find $W/of3_tmpl0* -name '*_model.pdb' 2>/dev/null | wc -l)
echo "total poses: $TOT  (want 4000)"
echo "template cache entries: $(ls $W/tmpl_keep/template_cache/*.npz 2>/dev/null | wc -l)"
for S in 00 01 02 03; do
  echo "--- of3_tmpl$S.status"
  cat "$W/of3_tmpl$S.status" 2>/dev/null | grep -E "EXIT|COUNT_ASSERT|SEED_ASSERT|n_model_pdb"
done
