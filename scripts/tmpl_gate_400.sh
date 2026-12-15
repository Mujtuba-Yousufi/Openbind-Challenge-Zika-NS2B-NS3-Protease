#!/bin/bash
# Gate the templates-ON pool with the SAME instrument that gated the
# templates-OFF pool, under its own tag so the of3_400_* files -- the
# provenance of the scored 60.0 % entry -- are never touched.
# [[comparison-needs-one-instrument]]
set -u
P="."
PY="$P/.venv/Scripts/python.exe"
ROOT="<WINHOME>/boltz_bench/of3_tmpl"
TAG=of3tmpl

# The copy runs in another process. Wait for the pose count to REACH 4000 and
# then hold steady, so the gate never reads a half-written tree.
prev=-1
for i in $(seq 1 120); do
  n=$(find "$ROOT" -name '*_model.pdb' 2>/dev/null | wc -l)
  if [ "$n" -eq 4000 ] && [ "$n" -eq "$prev" ]; then break; fi
  prev=$n
  echo "waiting for copy: $n/4000 poses"
  sleep 20
done
n=$(find "$ROOT" -name '*_model.pdb' | wc -l)
if [ "$n" -ne 4000 ]; then echo "ABORT: $n/4000 poses present"; exit 1; fi
echo "=== pool ready: $n poses, $(ls -d "$ROOT"/blind_challenge_*/ | wc -l) compounds"

echo "=== phase dcat $(date -u +%H:%M:%SZ)"
"$PY" "$P/scripts/of3_gate_select.py" --phase dcat --root "$ROOT" --tag $TAG || exit 1
echo "=== phase pb $(date -u +%H:%M:%SZ)"
"$PY" "$P/scripts/of3_gate_select.py" --phase pb --root "$ROOT" --tag $TAG || exit 1
echo "=== DONE $(date -u +%H:%M:%SZ)"
"$PY" "$P/scripts/gate_rate.py" "$P/data/cofold_prod/of3tmpl_dcat.csv" \
      "$P/data/cofold_prod/of3tmpl_pb.csv" "TEMPLATES ON"
