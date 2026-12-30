"""models/uorf_translational_buffering_bottorff2022/generator/ must regenerate the committed
BNGL file byte-for-byte. Its rules are written once per nucleotide, so the file is generated."""

import sys
from pathlib import Path

MODEL_DIR = Path("models/uorf_translational_buffering_bottorff2022")


def test_generator_reproduces_committed_model():
    sys.path.insert(0, str(MODEL_DIR / "generator"))
    from build_bottorff2022 import STEM, build

    assert build() == (MODEL_DIR / f"{STEM}.bngl").read_text(encoding="utf-8")


def test_backward_step_needs_room_for_one_footprint():
    """A 40S moves from n100 to n99 only if no ribosome is at n70. The committed file has no
    backward scanning, so the comparison above does not cover these rules."""
    sys.path.insert(0, str(MODEL_DIR / "generator"))
    from build_bottorff2022 import build

    rules = build(backward=True).splitlines()
    rule = next(line for line in rules if line.startswith("  R_backscan_n100:"))
    assert ".MRNA(n70,n99,n100!1) ->" in rule
