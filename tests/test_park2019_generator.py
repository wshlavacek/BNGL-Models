"""models/ribosome_collision_quality_control_park2019/generator/ must regenerate the committed
BNGL file byte-for-byte. Its rules are written once per codon, so the file is generated."""

import sys
from pathlib import Path

MODEL_DIR = Path("models/ribosome_collision_quality_control_park2019")


def test_generator_reproduces_committed_model():
    sys.path.insert(0, str(MODEL_DIR / "generator"))
    from build_park2019 import STEM, build

    assert build() == (MODEL_DIR / f"{STEM}.bngl").read_text(encoding="utf-8")
