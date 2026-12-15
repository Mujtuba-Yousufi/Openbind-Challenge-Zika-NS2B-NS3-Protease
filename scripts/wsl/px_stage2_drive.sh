#!/bin/bash
# Stage 2 of the constraint program (PREREG_px_b2_group_swap.md, section 3).
# B2 first (the primary run: the 33 run-set compounds with the analogue constraint),
# then B0 (the SAME jobs with the constraint block removed: a wiring control only).
# One process per arm; px_constraint_run.sh prints counts and the #pocket: tally,
# because the engine exits 0 on skipped or silently-unconstrained queries.
set -u
W=$HOME/px_work/constraint
for ARM in B2 B0; do
  bash $W/px_constraint_run.sh $W/px_stage2_$ARM.json $W/out_stage2_$ARM 5 42
  echo "ARM_${ARM}_DONE $(date -u +%H:%M:%S)"
done
echo DRIVE_DONE
