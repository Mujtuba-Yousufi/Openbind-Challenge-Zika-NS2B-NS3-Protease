"""PoseBusters on the anchored poses, through the SAME path as the submission.

Our gate is spent at PB 199/200, so a constructed pose that fails pb22 is a
guaranteed LOSS, not a gamble. Any swap must therefore keep the shipped pose
wherever the anchored one does not clear the gate.
"""
import pathlib
import sys

PROJ = pathlib.Path(__file__).resolve().parents[2]
ANCHOR = pathlib.Path(__file__).resolve().parent / "anchor"

sys.path.insert(0, str(PROJ / "scripts"))
import pb_cofold as pb                                         # noqa: E402

pb.SUB = ANCHOR / "preds"
pb.OUT = ANCHOR
sys.argv = ["pb_cofold.py"]
raise SystemExit(pb.main())
