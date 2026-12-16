"""Read the NACA 0012 semispan-wing pressures from the vector plots of NASA TM-110148.

Applin's report prints its pressures only as plots. The 1995 electronic copy of it is
not a scan: every pressure tap is a separate vector symbol, so its centre can be read
to the precision of the file. This script reads the cruise-wing figures and writes one
row per run, station and surface, with one column per tap of Table 1.

1. Panels. Each plot page holds five panels, one per span station. The frame is the
   long horizontal axis, x/c = 0 to 1, and the vertical one, Cp = 1 at the bottom to
   -11 at the top. The labels give the station, and the caption the angle of attack.
2. Symbols. A circle, square or diamond is one dynamic pressure, 15, 30 or 60 psf in
   Figs. 4 and 5. A plus inside it marks the lower surface. Figs. 6 to 8 use a circle
   and a square for the suction off and on, at one dynamic pressure each.
3. Taps. A symbol must fall within 0.0005 in x/c of a tap of Table 1. The taps at
   x/c = 0 and 1 belong to both surfaces and are listed with the lower one, as plotted.

Two checks need nothing but the report. Figs. 6 to 8 plot the runs of Figs. 4 and 5
again, so every value read twice must agree to 0.0005 in Cp. And no tap may appear twice
in a run.

Only angles from -4 to 12 degrees are kept. Fig. 4 at 14, 16, 18 and 20 degrees repeats the
curves of 12 degrees; Figs. 6 and 7 show the runs at 14 to 18 degrees, and 20 degrees is
plotted nowhere else. The run at 12 degrees, 30 psf, suction on is only in Fig. 7 and is
taken from there. Tap 0.9962 of the upper surface at station 0.894 is left out at 15 psf in
Figs. 4 and 5 but plotted, erratic, in Fig. 6; it stays left out.

    python tm110148.py report.pdf [--csv tm110148_cruise.csv] [--check]

The report is not in the repository (17 MB). experiment/README.md says where it is and
gives its checksum, which this script requires. Reading it needs `pymupdf`.
--check fails if the values differ from the committed table.
"""
import argparse
from collections import defaultdict
import csv
import hashlib
from pathlib import Path
import re
import sys

import numpy as np

DATA = Path(__file__).resolve().parent/"experiment"
TABLE = DATA/"tm110148_cruise.csv"
SHA256 = "80fec058fe660f540e6ad2d0c2fff7b410a05b983af95e2d8d798e170aced7ab"
STATIONS = (.033, .185, .332, .472, .601, .716, .815, .894, .952, .988)
PRESSURES = (15, 30, 60)      # psf
FIGURES = {4: ("off", None), 5: ("on", None), 6: (None, 15), 7: (None, 30), 8: (None, 60)}
CP_BOTTOM, CP_TOP = 1., -11.
HIGHEST = 12                  # degrees
ONLY_IN_FIG_7 = ("on", 30, 12)


def taps():
    with open(DATA/"tm110148_taps.csv", newline="", encoding="utf-8") as f:
        return [float(r["x_over_c"]) for r in csv.DictReader(f)]


def symbol(drawing):
    """(shape, lower, centre) of a plotting symbol, or None."""
    kinds = [item[0] for item in drawing["items"]]
    r = drawing["rect"]
    centre = ((r.x0+r.x1)/2, (r.y0+r.y1)/2)
    if abs(r.width-r.height) > .02:
        return None
    if kinds.count("c") == 4 and abs(r.width-3.84) < .05:
        return "circle", kinds.count("l") == 3, centre
    if kinds.count("qu") == 1 and abs(r.width-3.84) < .05:
        return "square", kinds.count("l") == 2, centre
    if kinds.count("qu") == 1 and abs(r.width-5.1) < .1:
        return "diamond", kinds.count("l") == 2, centre
    return None


def distinct(rects):
    """The rectangles from the top of the page down, each once: every axis is drawn twice."""
    out = []
    for r in sorted(rects, key=lambda r: r.y0):
        if not out or r.y0-out[-1].y0 > 1:
            out.append(r)
    return out


def read_page(page, columns):
    """[(eta, shape, lower, tap index, cp)] and (figure, part) of a plot page."""
    text = page.get_text()
    figure = re.search(r"Figure (\d+)\.", text)
    if not figure or int(figure.group(1)) not in FIGURES:
        return None
    drawings = page.get_drawings()
    frames = distinct(d["rect"] for d in drawings if abs(d["rect"].width-432) < .1 and d["rect"].height < 4)
    uprights = distinct(d["rect"] for d in drawings if abs(d["rect"].height-86.4) < .1 and d["rect"].width < 4)
    if len(frames) != 5 or len(uprights) != 5:
        raise ValueError(f"page {page.number}: {len(frames)} axes")
    # The station labels: a number such as .033 to the right of an equals sign, inside a panel.
    words = [w for w in page.get_text("words") if re.fullmatch(r"\.\d{3}", w[4])]
    panels = []
    for across, up in zip(frames, uprights):
        label = [w for w in words if up.y0 < (w[1]+w[3])/2 < up.y1]
        if len(label) != 1:
            raise ValueError(f"page {page.number}: no station label")
        panels.append((float(label[0][4]), across.x0, across.x1, up.y0, up.y1))
    found, stray = [], 0
    legend_bottom = panels[0][3]
    for d in drawings:
        s = symbol(d)
        if s is None:
            continue
        shape, lower, (px, py) = s
        inside = [p for p in panels if p[3]-3 <= py <= p[4]+3 and p[1]-3 <= px <= p[2]+3]
        if len(inside) != 1:
            stray += py > legend_bottom+6
            continue
        eta, x0, x1, top, bottom = inside[0]
        x = (px-x0)/(x1-x0)
        tap = int(np.argmin(np.abs(np.array(columns)-x)))
        if abs(columns[tap]-x) > 5e-4:
            raise ValueError(f"page {page.number}, station {eta}: no tap at x/c = {x:.4f}")
        found.append((eta, shape, lower, tap, CP_TOP+(CP_BOTTOM-CP_TOP)*(py-top)/(bottom-top)))
    # Each curve starts at the first upper tap, drawn there with the lower surface's plus,
    # and ends at it. Drop the first of the two, and only if the values are the same.
    ends = {(eta, shape, cp) for eta, shape, lower, tap, cp in found if not lower and tap == 1}
    kept = [r for r in found if not (r[2] and r[3] == 1 and (r[0], r[1], r[4]) in ends)]
    if len(found)-len(kept) != len(ends):
        raise ValueError(f"page {page.number}: {len(found)-len(kept)} repeated points for {len(ends)} curves")
    if stray:
        raise ValueError(f"page {page.number}: {stray} symbols outside every panel")
    return int(figure.group(1)), text, kept


def angle(text):
    m = re.search(r"α\s*=\s*(-?)\s*(\d+)°", text)
    return None if m is None else int(m.group(1)+m.group(2))


def read(report):
    import pymupdf
    digest = hashlib.sha256(Path(report).read_bytes()).hexdigest()
    if digest != SHA256:
        raise SystemExit(f"{report} is not the copy that was read: SHA-256 {digest}")
    document = pymupdf.open(report)
    columns = taps()
    runs, again = {}, []
    alpha = None
    for number in range(len(document)):
        result = read_page(document[number], columns)
        if result is None:
            continue
        figure, text, found = result
        alpha = angle(text) if angle(text) is not None else alpha     # "Concluded" pages follow their first
        if alpha > HIGHEST:
            continue
        suction, pressure = FIGURES[figure]
        values = {}
        for eta, shape, lower, tap, cp in found:
            if pressure is None:
                key = (suction, PRESSURES[("circle", "square", "diamond").index(shape)], alpha, eta, lower, tap)
            else:
                key = (("off", "on")[("circle", "square").index(shape)], pressure, alpha, eta, lower, tap)
            if key in values:
                raise ValueError(f"page {number}: two symbols for {key}")
            values[key] = cp
        if pressure is None:
            runs.update(values)
        else:
            again.append((figure, values))
    return columns, runs, again


def rows(columns, runs):
    table = defaultdict(dict)
    for (suction, q, alpha, eta, lower, tap), cp in runs.items():
        table[suction, q, alpha, eta, "lower" if lower else "upper"][tap] = cp
    out = []
    for key in sorted(table, key=lambda k: (k[0], k[1], k[2], k[3], k[4])):
        out.append([*key[:3], f"{key[3]:.3f}", key[4],
                    *(f"{table[key][i]:.4f}" if i in table[key] else "" for i in range(len(columns)))])
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("report", type=Path)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    columns, runs, again = read(args.report)
    print(f"{len(runs)} pressures in {len({k[:3] for k in runs})} runs")
    for figure in (6, 7, 8):
        twice = [(abs(cp-runs[key]), key) for number, values in again if number == figure
                 for key, cp in values.items() if key in runs]
        once = [key for number, values in again if number == figure for key in values if key not in runs]
        worst, where = max(twice)
        print(f"Fig. {figure}: {len(twice)} values read again, largest difference {worst:.5f} in Cp; "
              f"{len(once)} not in Figs. 4 and 5")
        if worst > 5e-4:
            raise SystemExit(f"Fig. {figure} disagrees at {where}")
    for _, values in again:
        runs.update({key: cp for key, cp in values.items() if key[:3] == ONLY_IN_FIG_7})
    table = rows(columns, runs)
    header = ["suction", "q_psf", "alpha", "eta", "surface", *(f"{x:.4f}" for x in columns)]
    if args.csv:
        with open(args.csv, "w", newline="", encoding="utf-8") as f:
            csv.writer(f, lineterminator="\n").writerows([header, *table])
    if args.check:
        with open(TABLE, newline="", encoding="utf-8") as f:
            if [[str(v) for v in r] for r in [header, *table]] != list(csv.reader(f)):
                raise SystemExit(f"the values differ from {TABLE.name}")
        print(f"matches {TABLE.name}")


if __name__ == "__main__":
    main()
