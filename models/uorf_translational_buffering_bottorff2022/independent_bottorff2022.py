"""Independent simulation of the models of Bottorff et al. (2022), and the published conditions.

    python independent_bottorff2022.py        # simulate every digitized curve, about 5 min

`simulate` runs lattice_bottorff2022.c, which shares no code with NFsim or the BNGL file.
`condition` gives the parameters of any curve of Figs. 4, 6A, S2 and S3, from the figure legends,
Table 1 and the parameter tables in the authors' repository (rasilab/bottorff_2022, folder
computational/simulation_runs).
"""

from __future__ import annotations

import csv
import math
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGITIZED = HERE / "reference/bottorff2022_digitized.csv"
WORKERS = min(4, os.cpu_count() or 1)

# Parameter names of the lattice program and of the BNGL file
BNGL_NAME = {
    "k_cap": "k_cap_bind",
    "k_scan": "k_scan",
    "k_back": "k_backscan",
    "k_start_uorf2": "k_start_uorf2",
    "k_start_uorf3": "k_start_uorf3",
    "k_elong": "k_elong",
    "k_stall": "k_elong_stall",
    "k_recycle_uorf2": "k_recycle_uorf2",
    "k_recycle_uorf3": "k_recycle_uorf3",
    "k_front": "k_diss_front_hit",
    "k_rear80": "k_diss_back_hit_80S",
    "k_both40": "k_diss_both_hit_40S",
    "k_both80": "k_diss_both_hit_80S",
    "n_tc": "TC_0",
}


def compile_lattice() -> Path:
    program = Path(tempfile.mkdtemp()) / "lattice"
    source = HERE / "lattice_bottorff2022.c"
    subprocess.run(
        [os.environ.get("CC", "cc"), "-O2", "-o", str(program), str(source), "-lm"], check=True
    )
    return program


def simulate(program: Path, time: float, seed: int, batches: int = 20, **parameters) -> dict:
    """{quantity: (mean, standard error)}, over batches of the simulated time. Kinds of event are
    in /s; scanning, elongating, collided and tc_free are time averages of numbers."""
    command = [str(program), repr(float(time)), str(batches), str(seed)]
    command += [f"{name}={value!r}" for name, value in parameters.items()]
    text = subprocess.run(command, check=True, capture_output=True, text=True).stdout
    rows = [line.split(",") for line in text.splitlines()]
    return {name: tuple(map(float, rest)) for name, *rest in rows if name != "time"}


def simulate_all(program: Path, jobs: list[dict]) -> list[dict]:
    with ThreadPoolExecutor(WORKERS) as pool:
        return list(pool.map(lambda job: simulate(program, **job), jobs))


def collision(rate: float) -> dict:
    """Collision-mediated 40S dissociation; the queuing model at rate 0."""
    return {"k_front": rate, "k_both40": rate, "k_both80": rate}


def hit_80s(rate: float) -> dict:
    """80S-hit dissociation."""
    return {"k_rear80": rate, "k_both80": rate}


def condition(figure: str, panel: str, facet: str, series: str, x: float) -> dict:
    """Parameters of one published point, by their names in the lattice program."""
    start = {"10": 0.5, "50": 5.0, "2": 0.1, "80": 20.0}  # baseline uORF initiation, %
    codons = {"60": 21, "63": 22, "66": 23}  # d_stall, nt
    recycle = {"1": 495.0, "100": 2 / 99}  # continued scanning, %
    key = figure + panel
    p = {"codons": 21, "k_cap": 2.0**x, "k_recycle_uorf2": 5.0, "k_stall": 0.001}
    if key == "4A":
        rate = {"10": 45.0, "90": 5 / 9}[facet]
        p |= {"k_start_uorf2": start[series], "k_stall": 5.0, "k_recycle_uorf2": rate}
    elif key in ("4B", "S2A"):
        reinitiation = facet if key == "4B" else "0.2"
        p |= {
            "codons": 100 if key == "4B" else int(series),
            "k_start_uorf2": start[series] if key == "4B" else 20.0,
            "k_recycle_uorf2": {"0.2": 2495.0, "75": 1.7}[reinitiation],
            "k_scan": 2.0,
            "k_elong": 2.0,
            "k_stall": 2.0,
            **hit_80s(200.0),
        }
    elif key in ("4C", "S2C"):
        p |= {"codons": codons[facet], "k_start_uorf2": start[series]}
    elif key == "4D":
        p |= {"codons": 22, "k_start_uorf2": start[series], **collision(float(facet))}
    elif key in ("4E", "S3A"):
        first, second = facet.split("/") if key == "4E" else ("100", "100")
        one, two = series.split("/") if key == "4E" else ("100", series)
        rate = {"0": 0.0, "20": 4 / 3, "100": 200.0}
        p |= {
            "codons": 22,
            "k_cap": 0.125,
            "n_tc": 2 ** int(x),
            "k_start_uorf2": rate[one],
            "k_start_uorf3": rate[two],
            "k_recycle_uorf2": recycle[first],
            "k_recycle_uorf3": recycle[second],
            "k_stall": 5.0,
        }
    elif key == "S2B":
        p |= {"codons": 22, "k_start_uorf2": 0.1, "k_recycle_uorf2": 1.7, **hit_80s(2.0)}
        p["k_stall"] = {"no": 2.0, "yes": 0.001}[series]
    elif key == "S2D":
        p |= {"codons": codons[facet], "k_start_uorf2": 0.5, "k_back": float(series)}
    elif key == "S2E":
        p |= {"codons": 22, "k_start_uorf2": 0.5, **collision(2.0 ** float(series))}
    elif key == "S2F":
        p |= {"codons": codons[facet], "k_start_uorf2": start[series], **collision(2.0)}
    elif key == "S3B":
        p |= {"codons": codons[facet], "k_start_uorf2": start[series], **hit_80s(2.0)}
        p |= {"k_recycle_uorf2": 2495.0, "k_scan": 2.0, "k_elong": 2.0}
    elif key == "6A":
        rate = {"dissociation": 2.0, "queuing": 0.0}[series]
        p |= {"codons": int(x) // 3 + 1, "k_cap": 0.024, "k_start_uorf2": 0.5}
        p |= {"k_back": float(facet), **collision(rate)}
    else:
        raise ValueError(key)
    return p


def run_time(p: dict) -> float:
    """Simulated time, s. The authors used 1e7 s. That is needed where proteins are rare: with a
    stall, or when few 40S survive uORF2. The others have many more events, and shorter runs are
    precise enough."""
    rare = p["k_stall"] < 0.1 or p["k_recycle_uorf2"] > 2000 and p["k_start_uorf2"] > 1
    if p["k_start_uorf2"] == 0 or not rare:
        return 1e6
    return 2e6 if p.get("k_back", 0) > 1 else 1e7


def digitized() -> list[dict]:
    with DIGITIZED.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    return [r | {k: float(r[k]) for k in ("x", "value", "uncertainty")} for r in rows]


def log2(rate: tuple[float, float]) -> tuple[float, float]:
    mean, error = rate
    return (math.log2(mean), error / mean / math.log(2)) if mean else (-math.inf, math.inf)


def fraction(start: tuple[float, float], skip: tuple[float, float]) -> tuple[float, float]:
    """Percentage of 40S that start at a codon, of those that start or scan past it."""
    (a, ea), (b, eb) = start, skip
    return 100 * a / (a + b), 100 * math.hypot(b * ea, a * eb) / (a + b) ** 2


def compare(program: Path, seed: int = 1) -> list[dict]:
    """The digitized points with the simulated `model` value and its standard error `se`."""
    points = digitized()
    jobs = [condition(*(r[k] for k in ("figure", "panel", "facet", "series", "x"))) for r in points]
    # Fig. 6A is divided by the largest output of all its runs, which is that of the mRNA without
    # a uORF2 start codon and without backward scanning (authors' analyze_results.Rmd)
    jobs.append(condition("6", "A", "0", "queuing", 63) | {"k_start_uorf2": 0.0})
    jobs = [{"time": run_time(p), "seed": seed + i, **p} for i, p in enumerate(jobs)]
    *results, control = simulate_all(program, jobs)
    control, control_error = log2(control["protein"])
    for r, out in zip(points, results, strict=True):
        key = r["figure"] + r["panel"]
        if key == "S2C":
            r["model"], r["se"] = fraction(out["uorf2_init"], out["uorf2_pass"])
        elif key == "S3A":
            r["model"], r["se"] = fraction(out["uorf3_init"], out["uorf3_pass"])
        else:
            r["model"], r["se"] = log2(out["protein"])
        if key == "6A":
            r["model"], r["se"] = r["model"] - control, math.hypot(r["se"], control_error)
    return points


def main() -> None:
    last = None
    for r in compare(compile_lattice()):
        curve = " ".join((r["figure"] + r["panel"], r["facet"], r["series"]))
        print(f"\n{curve}\n  " if curve != last else "", end="")
        last = curve
        print(f"{r['value']:.2f}/{r['model']:.2f}({r['se']:.2f})", end="  ")
    print()


if __name__ == "__main__":
    main()
