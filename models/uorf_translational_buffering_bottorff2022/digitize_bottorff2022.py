"""Digitize the simulated curves of Bottorff et al. (2022): Figs. 4, 6A, S2 and S3.

    python digitize_bottorff2022.py FIG4.tif FIG6.tif S2.eps S3.eps

needs Pillow (uv sync --group digitize), Ghostscript (gs) and pdftocairo. The files are the
original-size figures and the supporting information of doi:10.1371/journal.pgen.1010460
(CC BY 4.0):
https://journals.plos.org/plosgenetics/article/figure/image?size=original&id=10.1371/journal.pgen.1010460.g004
https://journals.plos.org/plosgenetics/article/file?id=10.1371/journal.pgen.1010460.s002&type=supplementary
and the same with g006 and s003.

Figs. S2 and S3 are vector graphics, so their points are the vertices of the plotted lines, exact
to about 0.01 in log2 units. Fig. S3A is the exception among them: vertices on a straight line
were dropped by the drawing program and are missing here too. One line of Fig. S2D (60 nt,
0.625 nt/s) is not in the file.

Figs. 4 and 6A are bitmaps. The axes are calibrated on the tick marks, and the values on the
regularly spaced axis (loading rate, ternary complexes or d_stall) are known. A marker is a disc
of 15 pixels radius. It is found by sliding a slightly smaller disc along the line of its known
value and keeping the positions where it contains only the color of its series or of others that
may cover it. Markers are drawn 3 pixels off their lines, as the legend keys show; this is
corrected. A marker that is less than half visible is left out.
"""

from __future__ import annotations

import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "skills/curate-model/scripts"))
from digitize import Axis, index_runs, near_colour, write_csv  # noqa: E402

PURPLE, BLUE, TEAL, GREEN, YELLOW = "26.6", "20.7", "14.5", "13.3", "73.2"  # red channel, %
RGB = {"purple": (68, 1, 84), "teal": (37, 132, 142), "yellow": (187, 223, 39)}
LOADING = [-6, -5, -4, -3, -2]  # log2 of k_cap_bind

# Vector panels: figure, panel, facet; left edge of the axes and range of rows searched (pt); two
# ticks of the ordinate as (row, value); {color: series}
S2 = [
    ("A", "", 35.8, (0, 70), (54.34, -14), (18.64, -10), {PURPLE: "21", YELLOW: "100"}),
    ("B", "", 187.4, (0, 70), (56.29, -6), (24.41, -4), {PURPLE: "no", YELLOW: "yes"}),
    ("C", "60", 344.5, (0, 90), (53.22, 50), (28.84, 100), {PURPLE: "10", YELLOW: "50"}),
    ("C", "63", 398.7, (0, 90), (53.22, 50), (28.84, 100), {PURPLE: "10", YELLOW: "50"}),
    *(
        ("D", facet, left, (130, 200), (169.59, -10), (153.62, -8), series)
        for facet, left, series in (
            ("60", 38.7, {PURPLE: "0", GREEN: "2.5", YELLOW: "3.75"}),
            ("63", 85.5, {PURPLE: "0", BLUE: "0.625", GREEN: "2.5", YELLOW: "3.75"}),
            ("66", 132.3, {PURPLE: "0", BLUE: "0.625", GREEN: "2.5", YELLOW: "3.75"}),
        )
    ),
    (
        "E",
        "",
        309.9,
        (100, 200),
        (159.70, -10),
        (135.02, -8),
        {PURPLE: "-9", TEAL: "-4", YELLOW: "1"},
    ),
    ("F", "60", 38.9, (240, 310), (291.77, -11), (261.61, -9), {PURPLE: "10", YELLOW: "50"}),
    ("F", "63", 93.0, (240, 310), (291.77, -11), (261.61, -9), {PURPLE: "10", YELLOW: "50"}),
]
S3 = [
    ("A", "", 36.7, (0, 80), (76.66, 0), (26.35, 100), {PURPLE: "20", YELLOW: "100"}),
    ("B", "60", 204.5, (0, 75), (64.49, -20), (38.44, -10), {PURPLE: "2", YELLOW: "80"}),
    ("B", "63", 258.6, (0, 75), (64.49, -20), (38.44, -10), {PURPLE: "2", YELLOW: "80"}),
]

# Bitmap panels of Fig. 4: column of the ordinate, its rows, tick values from the top down, the two
# facets, known abscissae, and {color: series}
ALL_TC = list(range(11))
FIG4 = [
    ("A", 336, (375, 636), (-4, -6), ("10", "90"), LOADING, {"purple": "10", "yellow": "50"}),
    (
        "B",
        368,
        (1239, 1500),
        (-5, -10, -15),
        ("0.2", "75"),
        LOADING,
        {"purple": "2", "yellow": "80"},
    ),
    ("C", 368, (1984, 2388), (-8, -10), ("60", "63"), LOADING, {"purple": "10", "yellow": "50"}),
    ("D", 2344, (326, 658), (-8, -10, -12), ("0", "2"), LOADING, {"purple": "10", "yellow": "50"}),
    (
        "E",
        2449,
        (1463, 2063),
        (-5, -10),
        ("1/100", "100/1"),
        ALL_TC,
        {"purple": "100/0", "teal": "0/100", "yellow": "100/100"},
    ),
]
D_STALL = [3 * (n - 1) for n in (*range(15, 28), 30, 31, 33)]


def vector_lines(eps: Path) -> list[tuple[str, np.ndarray]]:
    """(red channel as text, vertices in pt) of every stroked path in an EPS file."""
    with tempfile.TemporaryDirectory() as tmp:
        pdf, svg = Path(tmp) / "f.pdf", Path(tmp) / "f.svg"
        gs = ["gs", "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-dEPSCrop", "-sDEVICE=pdfwrite"]
        subprocess.run([*gs, "-o", str(pdf), str(eps)], check=True)
        subprocess.run(["pdftocairo", "-svg", str(pdf), str(svg)], check=True)
        text = svg.read_text(encoding="utf-8")
    out = []
    for tag in re.findall(r"<path[^>]*>", text[text.index("</defs>") :]):
        color = re.search(r'stroke="rgb\(([\d.]+)%', tag)
        if not color:
            continue
        points = re.findall(r"[ML] (\S+) (\S+)", re.search(r' d="([^"]*)"', tag)[1])
        xy = np.array(points, dtype=float)
        matrix = re.search(r'transform="matrix\(([^)]*)\)"', tag)
        if matrix:
            a, b, c, d, e, f = map(float, matrix[1].split(","))
            xy = np.column_stack([a * xy[:, 0] + c * xy[:, 1] + e, b * xy[:, 0] + d * xy[:, 1] + f])
        out.append((color[1], xy))
    return out


def read_vector(figure: str, eps: Path, panels: list) -> list[tuple]:
    lines = [(color, xy) for color, xy in vector_lines(eps) if len(xy) >= 5]
    out = []
    for panel, facet, left, (top, bottom), (row1, value1), (row2, value2), series in panels:
        for color, name in series.items():
            found = [
                xy
                for c, xy in lines
                if c.startswith(color) and abs(xy[0, 0] - left) < 1 and top < xy[0, 1] < bottom
            ]
            assert len(found) == 1, (figure, panel, facet, name, len(found))
            xy = found[0]
            values = value1 + (xy[:, 1] - row1) * (value2 - value1) / (row2 - row1)
            if (figure, panel) == ("S3", "A"):
                known = 10 * (xy[:, 0] - xy[0, 0]) / (xy[-1, 0] - xy[0, 0])
                assert np.abs(known - known.round()).max() < 0.02
                known = known.round().astype(int)
            else:
                known = LOADING
                assert len(xy) == 5
            unit = abs((value2 - value1) / (row2 - row1)) * 0.05
            out += [
                (figure, panel, facet, name, k, v, unit) for k, v in zip(known, values, strict=True)
            ]
    return out


def find_marker(own, ink, x: float, rows: tuple[int, int]) -> tuple[float, float] | None:
    """(center, uncertainty) of the disc in column x, in pixels, or None. A marker that is partly
    covered by another tends to be placed too far from it, by a few pixels."""
    radius = 13
    dy, dx = np.mgrid[-radius : radius + 1, -radius : radius + 1]
    inside = dy**2 + dx**2 <= radius**2
    dy, dx = dy[inside], dx[inside]
    best, keep = 0.0, []
    for shift in (-2, -1, 0, 1, 2):
        cols = dx + round(x) + shift
        for y in range(*rows):
            good = own[y + dy, cols].mean()
            if ink[y + dy, cols].mean() < 0.985 or good < 0.5:
                continue
            if good > best + 0.03:
                best, keep = good, [y]
            elif good > best - 0.03:
                keep.append(y)
    if not keep:
        return None
    return (min(keep) + max(keep)) / 2, max((max(keep) - min(keep)) / 2, 3 if best > 0.95 else 5)


def load(path: Path, shape: tuple[int, int]) -> np.ndarray:
    from PIL import Image

    image = np.asarray(Image.open(path).convert("RGB")).astype(int)
    if image.shape[:2] != shape:
        raise SystemExit(f"unexpected image size {image.shape} for {path}")
    return image


def tick_centers(dark: np.ndarray) -> list[float]:
    """Centers of the ticks in a strip beside an axis; one row per position along the axis."""
    return [run.mean() for run in index_runs(np.where(dark.all(1))[0])]


def read_fig4(path: Path) -> list[tuple]:
    image = load(path, (2553, 4012))
    dark, ink = image.max(2) < 110, (255 - image).sum(2) > 90
    out = []
    for panel, spine, (top, bottom), values, facets, known, series in FIG4:
        y_axis = Axis.from_ticks(
            tick_centers(dark[top : bottom - 4, spine - 9 : spine - 4]), values
        )
        base = bottom - (1 if panel == "D" else 0)
        xticks = np.array(tick_centers(dark[base + 6 : base + 11, spine - 9 : spine + 920].T))
        half = len(xticks) // 2
        print(f"Fig. 4{panel}: y residual {y_axis.residual:.1e}; x ticks {xticks.round(1)}")
        for facet, ticks in zip(facets, (xticks[:half], xticks[half:]), strict=True):
            columns = np.interp(known, np.linspace(known[0], known[-1], half), ticks + spine - 9)
            for color, name in series.items():
                own = near_colour(image, RGB[color], 45)
                for k, x in zip(known, columns, strict=True):
                    hit = find_marker(own, ink, x, (top - 20, bottom - 5))
                    if hit:
                        pixel = abs(y_axis(1.0) - y_axis(0.0))
                        value = y_axis(hit[0] - 3 - top)
                        out.append(("4", panel, facet, name, k, value, hit[1] * pixel))
    return out


def read_fig6(path: Path) -> list[tuple]:
    """Fig. 6A has the protein output on the horizontal axis; rows are the known d_stall."""
    image = load(path, (3827, 2998)).transpose(1, 0, 2)
    dark, ink = image.max(2) < 110, (255 - image).sum(2) > 90
    rows = np.array(tick_centers(dark[343:350, 360:1168].T)) + 360  # d_stall = 40, 50, ... 90
    slope = (rows[-1] - rows[0]) / 50
    at = rows[0] + slope * (np.array(D_STALL) - 40)
    out = []
    for facet, (left, right) in zip(
        ("0", "2.5", "3.75", "5"),
        ((355, 763), (802, 1207), (1246, 1652), (1690, 2096)),
        strict=True,
    ):
        axis = Axis.from_ticks(tick_centers(dark[left:right, 1177:1182]), (-6, -4, -2))
        for color, name in (("purple", "dissociation"), ("yellow", "queuing")):
            own = near_colour(image, RGB[color], 45)
            for d, y in zip(D_STALL, at, strict=True):
                hit = find_marker(own, ink, y + 3, (left, right))
                if hit:
                    pixel = abs(axis(1.0) - axis(0.0))
                    value = axis(hit[0] - left)
                    out.append(("6", "A", facet, name, d, value, hit[1] * pixel))
    return out


def main() -> None:
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    fig4, fig6, s2, s3 = map(Path, sys.argv[1:])
    rows = [
        *read_fig4(fig4),
        *read_fig6(fig6),
        *read_vector("S2", s2, S2),
        *read_vector("S3", s3, S3),
    ]
    write_csv(
        HERE / "reference/bottorff2022_digitized.csv",
        ("figure", "panel", "facet", "series", "x", "value", "uncertainty"),
        rows,
        comments=(
            "Simulated curves of Bottorff et al. (2022), doi:10.1371/journal.pgen.1010460",
            "(CC BY 4.0). Written by digitize_bottorff2022.py",
            "facet and series are the column heading and legend entry of the panel",
            "x: log2 of ribosome loading (/s); in 4E and S3A of the number of TC;",
            "in 6A d_stall (nt)",
            "value: log2 of protein output (/s), in 6A relative to no uORF2 start codon and no",
            "backward scanning; uORF initiation (%) in S2C and S3A",
        ),
        fmt=".5g",
    )
    print(len(rows), "points")


if __name__ == "__main__":
    main()
