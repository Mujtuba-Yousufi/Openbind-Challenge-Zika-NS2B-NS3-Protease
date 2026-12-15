#!/bin/bash
# B0 -> B2 -> B1 over all 150 bench queries, one process per arm.
# B2 second so the primary comparison (B2 vs B0) lands first.
set -u
W=$HOME/px_work/constraint
for ARM in B0 B2 B1; do
  bash $W/px_constraint_run.sh $W/px_bench_$ARM.json $W/out_$ARM 5 42
  echo "ARM_${ARM}_DONE $(date -u +%H:%M:%S)"
done
echo DRIVE_DONE
