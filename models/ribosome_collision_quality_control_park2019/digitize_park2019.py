"""Digitize Fig. 3B and 3C of Park and Subramaniam (2019).

    python digitize_park2019.py FIG3.tif        # needs Pillow: uv sync --group digitize

FIG3.tif is the original-size figure from the journal (2965 x 2177 pixels):
https://journals.plos.org/plosbiology/article/figure/image?size=original&id=10.1371/journal.pbio.3000396.g003
The article is distributed under CC BY 4.0. The figure is a bitmap in the PDF too, at half this
resolution, so there is no vector route.

Axes are calibrated on the tick marks. The nine initiation rates are 2^-8 to 2^0 /s, so abscissae
are not measured. A marker is found by sliding its shape, taken from the legend key, down the column
of its initiation rate. All positions where the shape contains only the color of its series, or
other ink that may cover it, are kept, and the middle one is the reading. The reference point is
where the plotted line meets the marker. For triangles that is the centroid, as the level parts of
the TJ and SAT lines show. Circles and diamonds are drawn a few pixels off their lines, in the
legend and in the panels alike, so for them it is the height of the legend line. The choice was
checked against the simulation tables in the authors' repository, which are not redistributed here:
the largest error is 4e-4 /s. A marker that is less than 60% visible, or whose position is uncertain
by more than 3 pixels either way, is left out. One pixel is 1.1e-4 /s in panel C and 1.6e-4 /s in B.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "skills/curate-model/scripts"))
from digitize import Axis, index_runs, near_colour, write_csv  # noqa: E402

# panel: rows and columns searched, y tick values from the top down, {series: (color, legend key)}
PANELS = {
    "B": (
        (1300, 2010),
        (340, 1060),
        (0.09, 0.06, 0.03, 0.0),
        {
            "TJ": ((153, 153, 153), (1169, 1510)),
            "SAT": ((230, 159, 0), (1169, 1630)),
            "CSAT": ((86, 180, 233), (1169, 1751)),
            "CAT": ((0, 158, 115), (1169, 1871)),
        },
    ),
    "C": (
        (1300, 2010),
        (1800, 2520),
        (0.06, 0.04, 0.02, 0.0),
        {
            "1": ((68, 1, 84), (2683, 1524)),
            "2": ((67, 62, 133), (2683, 1615)),
            "3": ((46, 111, 142), (2683, 1704)),
            "4": ((31, 154, 138), (2683, 1794)),
            "5": ((77, 195, 107), (2683, 1884)),
            "6": ((187, 223, 39), (2683, 1973)),
        },
    ),
}
K_INIT = [2.0**e for e in range(-8, 1)]
SHRINK = 2  # pixels taken off each side of a marker shape, for anti-aliased edges
MIN_VISIBLE, MAX_SPREAD = 0.6, 3.0


def legend_shape(mask, x, y, triangle):
    """Marker outline from its legend key, as (row, left, right) about its reference point."""
    window = mask[y - 45 : y + 46, x - 45 : x + 46]
    rows = {r - 45: np.where(window[r])[0] - 45 for r in range(91) if window[r].any()}
    widths = {r: c.max() - c.min() for r, c in rows.items()}
    line = [r for r, w in widths.items() if w >= max(widths.values()) - 2]
    solid = [r for r in rows if r not in range(min(line) - 1, max(line) + 2)]
    every = np.arange(min(solid) + SHRINK, max(solid) - SHRINK + 1)
    left = np.interp(every, solid, [rows[r].min() for r in solid]) + SHRINK
    right = np.interp(every, solid, [rows[r].max() for r in solid]) - SHRINK
    center = np.mean([(rows[r].min() + rows[r].max()) / 2 for r in solid])
    middle = (
        np.average(every, weights=np.maximum(right - left, 0))
        if triangle
        else (min(line) + max(line)) / 2
    )
    return [
        (r - middle, a - center, b - center)
        for r, a, b in zip(every, left, right, strict=True)
        if b >= a
    ]


def find_marker(own, other, shape, x, rows):
    """(row, half-range, visible fraction) of the marker in column x, or None. `own` and `other`
    are running sums along each row, so the pixels in columns a to b are sums[b] - sums[a]."""
    ys = np.arange(*rows)
    good, cover, total = np.zeros(len(ys)), np.zeros(len(ys)), 0
    for dy, a, b in shape:
        row, lo, hi = np.round(ys + dy).astype(int), round(x + a), round(x + b) + 1
        total += hi - lo
        good += own[row, hi] - own[row, lo]
        cover += other[row, hi] - other[row, lo]
    fits = good + cover >= 0.985 * total
    if not fits.any():
        return None
    visible = good / total
    best = visible[fits].max()
    keep = ys[fits & (visible > best - 0.05)]
    return (keep.min() + keep.max()) / 2, (keep.max() - keep.min()) / 2, best


def running_sum(mask):
    return np.pad(np.cumsum(mask, axis=1), ((0, 0), (1, 0)))


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    from PIL import Image

    image = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
    if image.shape != (2177, 2965, 3):
        raise SystemExit(f"unexpected image size {image.shape}")
    dark = image.sum(-1) < 200
    ink = (255 - image).sum(-1) > 90  # any color, including blends at the edge of two series
    out = []
    for panel, ((r0, r1), (c0, c1), values, series) in PANELS.items():
        box = dark[r0:r1, c0:c1]
        spine_x = c0 + np.where(box.sum(0) > 400)[0].min()
        spine_y = r0 + np.where(box.sum(1) > 400)[0].max()
        yticks = [
            r0 + run.mean()
            for run in index_runs(np.where(dark[r0:r1, spine_x - 8 : spine_x - 3].all(1))[0])
        ]
        xticks = [
            c0 + run.mean()
            for run in index_runs(np.where(dark[spine_y + 4 : spine_y + 9, c0:c1].all(0))[0])
        ]
        y_axis = Axis.from_ticks(yticks, values)
        x_axis = Axis.from_ticks(xticks, [2.0**e for e in range(-8, 1, 2)], log=True)
        slope = (xticks[-1] - xticks[0]) / 8
        columns = [xticks[0] + slope * i for i in range(9)]
        print(
            f"panel {panel}: tick residuals {y_axis.residual:.1e} /s, {x_axis.residual:.1e} decades"
        )
        masks = {name: near_colour(image, color, 45) for name, (color, _) in series.items()}
        for name, (_, key) in series.items():
            shape = legend_shape(masks[name], *key, triangle=name in ("TJ", "SAT"))
            own, other = running_sum(masks[name]), running_sum(ink & ~masks[name])
            for k, x in zip(K_INIT, columns, strict=True):
                rows = (spine_y - 660, spine_y - 20)
                tries = [find_marker(own, other, shape, x + dx, rows) for dx in range(-3, 4)]
                hit = max((t for t in tries if t), key=lambda t: t[2], default=None)
                if hit and hit[2] >= MIN_VISIBLE and hit[1] <= MAX_SPREAD:
                    pixel = abs(y_axis(1.0) - y_axis(0.0))
                    out.append((panel, name, repr(k), y_axis(hit[0]), max(hit[1], 1.0) * pixel))
    write_csv(
        HERE / "reference/park2019_fig3_digitized.csv",
        ("panel", "series", "k_init_per_s", "protein_per_s", "uncertainty_per_s"),
        out,
        comments=(
            "Fig. 3B and 3C of Park and Subramaniam (2019), doi:10.1371/journal.pbio.3000396, CC BY 4.0",
            "series: model in panel B, number of stall codons (CSAT) in panel C",
            "written by digitize_park2019.py; markers hidden by others are left out",
        ),
        fmt=".6g",
    )


if __name__ == "__main__":
    main()
