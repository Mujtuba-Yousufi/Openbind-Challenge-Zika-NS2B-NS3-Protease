#!/usr/bin/env bash
# Two Protenix arms over the same 62 compounds, differing ONLY in gamma0.
#
# Pre-registered in data/cofold_prod/PREREG_gamma0_displacement.md.
#
# NOTE: every path lives INSIDE this file on purpose. `wsl.exe bash -lc` loses
# $-variables, and a leading-/ argv element gets rewritten by Git Bash to
# C:/Program Files/Git/... Invoke by a RELATIVE path:
#   wsl.exe bash scripts/wsl/gamma0_probe.sh
#
# The click CLI (`protenix pred`) cannot set gamma0, so this calls
# runner/inference.py directly: parse_sys_args() takes arbitrary `--dotted.key
# value` pairs and applies them AFTER the model-specific config block, so the
# override wins while N_cycle=10 is preserved.
set -u

PXENV=$HOME/.local/share/mamba/envs/px
PY="$PXENV/bin/python"
RUNNER="$PXENV/lib/python3.11/site-packages/runner/inference.py"
WORK=$HOME/px_gamma0
TARGETS=data/cofold_prod/gamma0_targets.json
SRC=$HOME/px_work/inputs
MODEL=protenix_base_20250630_v1.0.0
SEED=42
SAMPLES=5
SUM="$WORK/summary.txt"

mkdir -p "$WORK"
: > "$SUM"

# ---- 1. subset the PRODUCTION json chunks to the target compounds ----------
"$PY" - "$TARGETS" "$SRC" "$WORK" <<'PY'
import json, pathlib, sys
tgt_path, src, work = sys.argv[1], pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3])
want = {t["name"] for t in json.load(open(tgt_path, encoding="utf-8"))}
got, seen = [], set()
for i in ("00", "01", "02", "03"):
    for q in json.load(open(src / ("px_blinded%s.json" % i), encoding="utf-8")):
        if q["name"] in want and q["name"] not in seen:
            seen.add(q["name"]); got.append(q)
missing = sorted(want - seen)
assert not missing, "targets absent from the production JSONs: %s" % missing[:5]
assert len(got) == len(want), (len(got), len(want))
json.dump(got, open(work / "targets.json", "w", encoding="utf-8"), indent=1)
print("SUBSET_OK n=%d" % len(got))
PY
echo "SUBSET_EXIT=$?" >> "$SUM"
grep -q . "$WORK/targets.json" || { echo "NO_INPUT" >> "$SUM"; exit 1; }

{
  echo "MODEL=$MODEL SEED=$SEED SAMPLES=$SAMPLES"
  echo "N_QUERIES=$("$PY" -c "import json,sys;print(len(json.load(open(sys.argv[1]))))" "$WORK/targets.json")"
  echo "STARTED=$(date -u '+%Y-%m-%d %H:%M:%S UTC')"
} >> "$SUM"

# ---- 2. the two arms, one knob --------------------------------------------
run_arm () {
  # ⛔ One `local` per name. Bash expands EVERY word of a `local` command before
  # executing it, so `local tag="$1" out="$WORK/$tag"` expands $tag against the
  # (unset) GLOBAL scope and dies under `set -u` with "tag: unbound variable".
  local tag="$1"
  local g="$2"
  local out="$WORK/$tag"
  local t0
  t0=$(date +%s)
  mkdir -p "$out"
  "$PY" "$RUNNER" \
      --input_json_path "$WORK/targets.json" \
      --dump_dir "$out" \
      --model_name "$MODEL" \
      --seeds "$SEED" \
      --sample_diffusion.N_sample "$SAMPLES" \
      --sample_diffusion.gamma0 "$g" \
      > "$WORK/$tag.log" 2>&1
  local rc=$?
  local ncif=$(find "$out" -name '*.cif' 2>/dev/null | wc -l)
  local ndir=$(find "$out" -mindepth 1 -maxdepth 1 -type d 2>/dev/null | wc -l)
  {
    echo "ARM=$tag gamma0=$g EXIT=$rc SEC=$(( $(date +%s) - t0 ))"
    echo "  N_DIR=$ndir N_CIF=$ncif"
    # the override must have landed AND N_cycle must be untouched
    echo "  CONFIG_LINE=$(grep -m1 'Using params for model' "$WORK/$tag.log" | sed 's/.*Using params/Using params/')"
    echo "  GAMMA0_SEEN=$(grep -m1 -o 'gamma0[^,}]*' "$WORK/$tag.log" | head -1)"
  } >> "$SUM"
  return $rc
}

run_arm ctrl 0.8
run_arm test 0.0

{
  echo "FINISHED=$(date -u '+%Y-%m-%d %H:%M:%S UTC')"
  echo "--- errors ---"
  grep -ih "error\|traceback\|exception\|out of memory" "$WORK"/ctrl.log "$WORK"/test.log \
    | sort -u | head -15
  echo "GAMMA0_PROBE_DONE"
} >> "$SUM"
cat "$SUM"
