"""Reproduce the template-parser failure outside the model run.

The worker log said:
  Failed to process CIF file .../7I9J.cif: invalid literal for int() with base 10: np.str_('A')
which points at metadata.get_asym_id_to_canonical_seq_dict's `int(entity_id)`.
Confirm that, and print what the CIF actually offers, so the fix is aimed at a
measured cause rather than a guess.
"""
import sys
import traceback

from openfold3.core.data.primitives.structure.metadata import (
    get_asym_id_to_canonical_seq_dict,
)

path = sys.argv[1]

# same loader the preprocessor uses
from openfold3.core.data.pipelines.preprocessing.template import _load_ciffile

cf = _load_ciffile(path)
print("block categories:", sorted(cf.block.keys()))

for cat in ("entity", "entity_poly", "pdbx_poly_seq_scheme", "struct_asym"):
    if cat in cf.block:
        cols = sorted(cf.block[cat].keys())
        print("\n[%s] columns: %s" % (cat, cols))
        for c in cols[:6]:
            a = cf.block[cat][c].as_array()
            print("   %-18s %r" % (c, a[:6]))
    else:
        print("\n[%s] ABSENT" % cat)

print()
try:
    d = get_asym_id_to_canonical_seq_dict(cf)
    print("OK:", {k: (v[:30] + "..." if len(v) > 30 else v) for k, v in d.items()})
except Exception:
    print("FAILED as in the run:")
    traceback.print_exc()
