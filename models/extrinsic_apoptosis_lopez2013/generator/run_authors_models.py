"""Simulate the authors' own PySB models and write the level-2 reference table.

    python run_authors_models.py EARM_CHECKOUT OUTPUT.csv

EARM_CHECKOUT is a clone of github.com/sorgerlab/earm at COMMIT. That repository has no
license, so none of its code is copied here; this script imports it from the clone. The code
dates from 2013 and writes reversible rules with the operator `<>`, which Python 3 dropped,
so the script works on a temporary copy where `<>` is replaced by `|`, PySB's current
spelling. Nothing else is changed. Needs PySB (1.17.0 was used) and BNGPATH.
"""

import csv
import importlib
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

COMMIT = "966c0c73ed791f8676854e6690ad79a6dbc47b0c"
RUNS = (
    ("M1a_fitted", "lopez_embedded", True),
    ("M1a_nominal", "lopez_embedded", False),
    ("M2a_nominal", "lopez_direct", False),
    ("M3a_nominal", "lopez_indirect", False),
)
OBSERVABLES = ("mBid", "aSmac", "cPARP")
TIMES = np.linspace(0, 20160, 1121)


def main(checkout: Path, output: Path) -> None:
    head = subprocess.run(
        ["git", "-C", str(checkout), "rev-parse", "HEAD"], capture_output=True, text=True
    )
    if head.stdout.strip() != COMMIT:
        raise SystemExit(f"{checkout} is not at {COMMIT}")
    fitted_file = (checkout / "EARM_2_0_M1a_fitted_params.txt").read_text()
    fitted = {k: float(v) for k, v in (row.split(", ") for row in fitted_file.splitlines())}

    from pysb.simulator import ScipyOdeSimulator

    with tempfile.TemporaryDirectory() as tmp, open(output, "w", newline="") as handle:
        shutil.copytree(checkout / "earm", Path(tmp) / "earm")
        for path in (Path(tmp) / "earm").rglob("*.py"):
            path.write_text(re.sub(r" <>(?=\s)", " |", path.read_text()))
        sys.path.insert(0, tmp)
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("model", "time_s", *OBSERVABLES))
        for label, module, use_fit in RUNS:
            model = importlib.import_module(f"earm.{module}").model
            values = {p.name: p.value for p in model.parameters}
            if use_fit:
                assert values.keys() == fitted.keys()
                values = fitted
            simulator = ScipyOdeSimulator(
                model,
                TIMES,
                integrator="lsoda",
                integrator_options={"rtol": 1e-9, "atol": 1e-6, "mxstep": 100000},
            )
            result = simulator.run(param_values=values).observables
            for i, time in enumerate(TIMES):
                numbers = (f"{result[name][i]:.9g}" for name in OBSERVABLES)
                writer.writerow((label, f"{time:g}", *numbers))
            print(label, len(model.species), "species", len(model.rules), "rules")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
