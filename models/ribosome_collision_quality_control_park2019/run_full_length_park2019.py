"""Run the 650-codon model in NFsim and write reference/park2019_full_length_nfsim.csv.

    BNGPATH=... python run_full_length_park2019.py [OUTPUT.csv]

The BNGL comes from generator/build_park2019.py, the same rules as the committed 60-codon file with
the published length and stall position. Rules whose rate constant is zero are dropped, which
changes nothing but the time NFsim needs to start. The 650-codon BNGL (over 1 MB) and XML
(over 10 MB) are not committed. NFsim runs with -utl 5 -connect: without -connect it is about
200 times slower. Each run is one long trajectory; the standard error comes from 25 equal blocks
of it after the first 2,000 s. Uses 4 processes and takes about an hour.
"""

from __future__ import annotations

import csv
import os
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE / "generator")]
from build_park2019 import FULL, build  # noqa: E402
from independent_park2019 import MODELS  # noqa: E402

BLOCKS, BURN_IN = 25, 2000
# model, number of stall codons, k_init, simulated time after burn-in (s)
CASES = [
    ("CSAT", 6, 1.0, 100_000),
    ("CSAT", 6, 0.5, 100_000),
    ("CSAT", 6, 0.25, 75_000),
    ("CSAT", 6, 0.125, 75_000),
    ("CSAT", 6, 0.03125, 150_000),
    ("CSAT", 1, 1.0, 50_000),
    ("CSAT", 2, 1.0, 75_000),
    ("TJ", 6, 1.0, 50_000),
    ("SAT", 6, 1.0, 50_000),
    ("CAT", 6, 1.0, 50_000),
    ("SAT", 6, 0.25, 100_000),
]


def with_parameters(text: str, model: str, n_stall: int, k_init: float, drop: bool = False) -> str:
    """The BNGL model with these parameter values, followed by writeXML instead of its actions."""
    names = ("no", "back", "front", "both")
    values = {f"k_abort_{n}_hit": v for n, v in zip(names, MODELS[model], strict=True)}
    values |= {"k_init": k_init, "n_stall": n_stall}
    for name, value in values.items():
        text, count = re.subn(rf"(?m)^(  {name} +)\S+", rf"\g<1>{value!r}", text)
        assert count == 1, name
    lines = text.split("begin actions")[0].splitlines()
    if drop:  # rules that never fire
        zero = {name for name, value in values.items() if value == 0}
        lines = [ln for ln in lines if not (ln.startswith("  R_") and ln.split()[-1] in zero)]
    return "\n".join(lines) + "\nwriteXML({overwrite=>1})\n"


def run(job):
    seed, (model, n_stall, k_init, duration) = job
    bng = Path(os.environ["BNGPATH"])
    with tempfile.TemporaryDirectory(prefix="park2019_") as tmp:
        source = Path(tmp) / "full.bngl"
        source.write_text(with_parameters(build(*FULL), model, n_stall, k_init, drop=True))
        subprocess.run(
            ["perl", bng / "BNG2.pl", source.name], cwd=tmp, check=True, capture_output=True
        )
        start, block = time.time(), duration // BLOCKS
        total = BURN_IN + duration
        assert block % 1000 == 0  # NFsim writes the counts every 1,000 s
        subprocess.run(
            [
                bng / "bin/NFsim",
                "-xml",
                "full.xml",
                "-sim",
                str(total),
                "-oSteps",
                str(total // 1000),
                "-seed",
                str(seed),
                "-utl",
                "5",
                "-connect",
                "-gml",
                "2147483647",
                "-o",
                "full.gdat",
            ],
            cwd=tmp,
            check=True,
            capture_output=True,
        )
        names = (Path(tmp) / "full.gdat").read_text().splitlines()[0].lstrip("#").split()
        data = dict(zip(names, np.loadtxt(Path(tmp) / "full.gdat").T, strict=True))
    edges = np.searchsorted(data["time"], BURN_IN + block * np.arange(BLOCKS + 1) - 0.5)
    row = {
        "model": model,
        "n_stall": n_stall,
        "k_init_per_s": k_init,
        "seed": seed,
        "time_s": duration,
    }
    for key, column in (("protein", "Obs_Protein"), ("aborted", "Obs_AbortedProtein")):
        rates = np.diff(data[column][edges]) / block
        row[f"{key}_per_s"] = f"{rates.mean():.6g}"
        row[f"{key}_sem"] = f"{rates.std(ddof=1) / BLOCKS**0.5:.3g}"
    print(row, f"{time.time() - start:.0f} s", flush=True)
    return row


def main() -> None:
    output = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else (HERE / "reference/park2019_full_length_nfsim.csv")
    )
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(run, enumerate(CASES, start=1)))
    with open(output, "w", newline="") as handle:
        handle.write("# 650-codon model in NFsim; written by run_full_length_park2019.py\n")
        writer = csv.DictWriter(handle, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
