#!/bin/bash
# Copy an OpenFold3 run's PDBs out to a Windows-visible path for scoring.
# $1 = WSL output dir name under ~/of3_work, $2 = destination dir name.
set -u
SRC="$HOME/of3_work/$1"
DST="$WINHOME_WSL/boltz_bench/armC/$2"

if [ ! -d "$SRC" ]; then
  echo "ABORT: $SRC does not exist" >&2
  exit 1
fi
N=$(find "$SRC" -name "*_model.pdb" | wc -l)
if [ "$N" -eq 0 ]; then
  echo "ABORT: no *_model.pdb under $SRC (OpenFold3 exits 0 on total failure)" >&2
  exit 1
fi
mkdir -p "$DST"
cp -r "$SRC/." "$DST/"
M=$(find "$DST" -name "*_model.pdb" | wc -l)
echo "source pdbs : $N"
echo "copied pdbs : $M"
if [ "$N" -ne "$M" ]; then
  echo "ABORT: copy incomplete ($N -> $M)" >&2
  exit 1
fi
echo "query dirs  : $(find "$SRC" -mindepth 1 -maxdepth 1 -type d | wc -l)"
echo "OK -> <WINHOME>/boltz_bench/armC/$2"
