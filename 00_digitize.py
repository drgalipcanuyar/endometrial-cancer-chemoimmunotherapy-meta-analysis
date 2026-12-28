"""Step 0 (optional). Digitize the source Kaplan-Meier curves -> data/source_curves.csv.

This step is documentation: the source slides and articles are copyrighted and are not redistributed, so steps 1 to 3
start from data/source_curves.csv. To repeat it, save the sources in one folder under the file names in RASTER and
VECTOR below and run:  python 00_digitize.py FOLDER [OUTPUT.csv]
The calibration constants are pixel positions in the original images, or page coordinates in the PDF files. Requires Pillow and pdfplumber.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from PIL import Image
from scipy import ndimage as ndi

# (trial, population): file, (x at 0 months, x at last tick, months at last tick), (y at 100%, y at 0%), minimum run length in pixels
RASTER = {
    ("NRG-GY018", "pMMR"): ("nrg_pmmr.jpg", (146, 997.5, 80), (196.5, 777), 4),          # ASCO 2026 presentation
    ("NRG-GY018", "dMMR"): ("nrg_dmmr.jpg", (145.5, 995.5, 80), (196, 776.5), 4),
    ("AtTEnd", "pMMR"): ("attend_nonmmrd.png", (333, 1644.5, 60), (44.5, 1031), 6),      # ESMO 2025 presentation
    ("AtTEnd", "dMMR"): ("attend_mmrd.png", (333, 1662.5, 60), (44.5, 993.5), 6),
    ("DUO-E", "pMMR"): ("duoe_pmmr.png", (215, 900, 69), (15, 352), 3),                  # ESMO 2026 presentation
    ("DUO-E", "dMMR"): ("duoe_dmmr.png", (625, 2629, 66), (56, 1041), 7),
}
COLORS = {
    "NRG-GY018": {"ICI": (139, 30, 30), "Control": (45, 92, 160)},
    "DUO-E": {"ICI": (25, 55, 97), "Control": (115, 115, 115), "olaparib arm": (133, 5, 80)},
    "AtTEnd": {"ICI": (60, 135, 150), "Control": (145, 40, 120)},
}
# population: file, page, stroke colors, top limit of the plot, (x at 0, x at last tick, months, y at 100%, y at 0%)
VECTOR = {
    "pMMR": ("ruby_2024.pdf", 5, {"ICI": (1.0, .7, .1, .5), "Control": (.25, 1.0, 1.0, .24)}, 470, (205.7, 501.0, 48, 477.7, 603.0)),
    "dMMR": ("ruby_2026.pdf", 5, {"ICI": (.255, .337, .588), "Control": (.682, .247, .216)}, 335, (114.9, 521.7, 68, 342.6, 515.7)),
}


def raster(folder, trial, pop, arm):
    """Follow the horizontal runs of one arm color from left to right."""
    f, (x0, x1, tm), (y1, y0), run = RASTER[(trial, pop)]
    a = np.asarray(Image.open(folder / f).convert("RGB")).astype(float)
    colors = COLORS[trial]
    dist = np.stack([np.sqrt(((a - np.array(c)) ** 2).sum(2)) for c in colors.values()] + [np.sqrt(((a - 255) ** 2).sum(2))])
    i = list(colors).index(arm)
    m = (dist.argmin(0) == i) & (dist[i] < 90)
    if trial == "AtTEnd":
        m[: int(y1) + 175, int(x0 + (x1 - x0) * .29):] = False  # legend
    if trial == "NRG-GY018":
        m[690:760, 160:380] = False  # legend
    h = ndi.binary_opening(m, np.ones((1, run), bool))
    xs = np.arange(int(round(x0)) + 1, int(round(x1)) + 1)
    ys = np.full(len(xs), np.nan)
    prev, ph = y1, (y0 - y1) / 100
    for j, x in enumerate(xs):
        r = np.where(h[int(y1) - 3:int(y0) - 2, x])[0] + int(y1) - 3
        if len(r) == 0:
            continue
        c = np.array([g.mean() for g in np.split(r, np.where(np.diff(r) > 1)[0] + 1)])
        c = c[(c > prev - 0.8 * ph) & (c < prev + (14 if pop == "dMMR" else 6) * ph)]
        if len(c) == 0:
            continue
        v = c[np.argmin(abs(c - prev))]
        ys[j] = v
        prev = max(prev, v)
    S, t = 1 - (ys - y1) / (y0 - y1), (xs - x0) / (x1 - x0) * tm
    last = np.where(~np.isnan(S))[0][-1] + 1
    S = pd.Series(S[:last]).ffill().fillna(1).clip(upper=1)
    return t[:last], np.minimum.accumulate(S.values)


def vector(folder, pop, arm):
    """Read the plotted path of one arm from the PDF page."""
    import pdfplumber
    f, page, colors, top, (x0, x1, tm, y1, y0) = VECTOR[pop]
    pg = pdfplumber.open(folder / f).pages[page - 1]
    c = next(c for c in pg.curves if len(c["pts"]) > 60 and c["top"] > top and c["stroking_color"] == colors[arm])
    p = np.array(c["pts"])
    p = p[: np.argmax(p[:, 0]) + 1]
    t = (p[:, 0] - x0) / (x1 - x0) * tm
    S = np.minimum.accumulate(np.clip(1 - (p[:, 1] - y1) / (y0 - y1), None, 1))
    d = pd.DataFrame({"t": np.round(t, 3), "S": S}).groupby("t").S.min()
    return d.index.values, d.values


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    folder = Path(sys.argv[1])
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parent / "data" / "source_curves.csv"
    rows = []
    for trial in ("NRG-GY018", "RUBY Part 1", "AtTEnd", "DUO-E"):
        for pop in ("pMMR", "dMMR"):
            for arm in ("ICI", "Control"):
                t, S = vector(folder, pop, arm) if trial == "RUBY Part 1" else raster(folder, trial, pop, arm)
                rows += [(trial, pop, arm, round(float(a), 5), round(float(b), 6)) for a, b in zip(t, S)]
    pd.DataFrame(rows, columns=["trial", "population", "arm", "time_months", "survival"]).to_csv(out, index=False)


if __name__ == "__main__":
    main()
