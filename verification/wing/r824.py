"""Read the measured lift slopes of the NACA 44-series sections from the scan of NACA Report 824.

Abbott, von Doenhoff and Stivers print them twice, and both are read here:

1. Fig. 38(a), page 32: the slope against the thickness, "smooth" and "rough", at a Reynolds number of 6 million. The two
   faired lines are traced. They are drawn through the 00, 14, 24, 44 and 230 series together. The symbols of the 44
   series lie under the others at 12% and 15%, so they are not read.
2. The plots of lift against incidence, pages 141 to 143. The symbols overlap, so the curves are traced instead, between
   the symbols: near -3, -1, 1 and 3 degrees. The smooth curves of 3, 6 and 9 million run together, and the bundle is read
   as one curve. The rough curve is at 6 million. Where the smooth and the rough run together, near -3 degrees on the
   thinner sections, the left edge is taken as the smooth curve and the right edge as the rough one.

The scan has one bit per pixel at 300 per inch. Pixels are turned into values between the grid lines nearest to them,
because the paper is not quite straight.

    python r824.py report.pdf [--check]

The report is not in the repository (26 MB). experiment/README.md says where it is and gives its checksum, which this
script requires. Reading it needs `pymupdf`. --check fails if the values differ from the committed tables.
"""
import argparse
import hashlib
from pathlib import Path
import sys

import numpy as np

DATA = Path(__file__).resolve().parent/"experiment"
SHA256 = "9f27283b704821192fc9dba4ed625f62002903b5127bc869cd04ac0a5cc54efd"
PITCH = 37.1                                           # pixels between grid lines of the lift plots: 2 degrees, or 0.1 in lift
# Page of the file, and roughly the pixel of zero incidence and of zero lift.
PLOTS = {"4412": (143, 1205.7, 1587.8), "4415": (144, 1238.7, 1626.5), "4418": (145, 1205., 1577.)}
BETWEEN = (-3, -1, 1, 3)                               # degrees: midway between the symbols
SLOPE_PAGE = 37
LEFT, WIDTH = 362., 1044.                              # Fig. 38(a): pixel of 6% thickness, and pixels from there to 24%
TOP = 500.                                             # pixel of a slope of 0.10 at 6%, which falls by 7 pixels to 24%
# Roughly where the faired lines run, to tell them from everything else in the figure: thickness in percent, smooth, rough.
GUIDE = np.array([(11., .1077, .1053), (12., .1073, .1047), (15., .1060, .1017), (18., .1045, .0980),
                  (21., .1027, .0926), (22.5, .1011, .0891)])


def dark(document, page):
    import pymupdf
    pix = document[page-1].get_pixmap(dpi=300, colorspace=pymupdf.csGRAY)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.stride)[:, :pix.width] < 128


def line_near(profile, at, reach=7):
    """Centre of the grid line near a pixel, from the number of dark pixels along each row or column."""
    low = int(round(at))-reach
    part = profile[low:low+2*reach+1].astype(float)
    part[part < .6*part.max()] = 0
    return low+(part*np.arange(len(part))).sum()/part.sum()


def runs(pixels):
    step = np.diff(np.r_[0, pixels.astype(int), 0])
    return list(zip(np.where(step == 1)[0], np.where(step == -1)[0]))


def lift_curves(page, x0, y0):
    """{surface: rows of (incidence, lift, scan rows averaged)}, one for each gap between symbols."""
    points = {"smooth": [], "rough": []}
    for y in range(int(y0-10.2*PITCH), int(y0+PITCH)):
        guess = x0+((y0-y)/PITCH*.1-.42)/.107/2*PITCH
        columns = [line_near(page[max(0, y-70):y+70].sum(0), x0+k*PITCH) for k in range(-4, 5)]
        low, high = int(guess-60), int(guess+60)
        steps = [round((y0-y)/PITCH)+j for j in (-1, 0, 1)]
        rows = [line_near(page[:, low-60:high+60].sum(1), y0-k*PITCH, 6) for k in steps]
        if min(abs(y-r) for r in rows) < 4:
            continue
        found = [(p+low, q+low) for p, q in runs(page[y, low:high])]
        found = [(p, q) for p, q in found if not any(p-2 <= c <= q+1 and q-p <= 6 for c in columns)]
        if not found or any(p-1.5 <= c <= q+.5 for c in columns for p, q in found):
            continue                                                                # a curve that touches a grid line
        lift = np.interp(-y, [-r for r in rows], [.1*k for k in steps])
        widths = [q-p for p, q in found]
        if len(found) == 2 and max(widths) <= 9 and 3 <= found[1][0]-found[0][1]+1 <= 14:
            at = (sum(found[0])/2-.5, sum(found[1])/2-.5)
        elif len(found) == 1 and widths[0] <= 11:                                   # the two curves run together
            at = (found[0][0]+1.5, found[0][1]-2.5)
        else:
            continue
        for surface, x, shift in zip(points, at, (-.1, .05)):
            alpha = float(np.interp(x, columns, [2.*k for k in range(-4, 5)]))
            if abs((alpha-shift+100) % 2-1) <= .45:
                points[surface].append((alpha, lift))
    out = {}
    for surface, p in points.items():
        p = np.array(p)
        out[surface] = []
        for middle in BETWEEN:
            mine = p[np.abs(p[:, 0]-middle) < .7]
            level = mine[:, 1]-.107*mine[:, 0]
            mine = mine[np.abs(level-np.median(level)) < .012]                      # leaves out pieces of a symbol
            out[surface].append((mine[:, 0].mean(), mine[:, 1].mean(), len(mine)))
    return out


def faired_slopes(page):
    """{surface: slope at 12% to 21% thickness}, from a parabola through the traced line around each."""
    marks = {"smooth": [], "rough": []}
    lines = (.12, .11, .10, .09, .08)
    for x in range(int(LEFT+5/18*WIDTH), int(LEFT+16.5/18*WIDTH)):
        thickness = 6+18*(x-LEFT)/WIDTH
        at = [line_near(page[:, x-60:x+61].sum(1), TOP+7*(thickness-6)/18-(v-.10)/.01*58.5, 8) for v in lines]
        first = int(at[0])+6
        for p, q in runs(page[first:int(at[-1])-6, x]):
            y = first+(p+q-1)/2
            value = float(np.interp(y, at, lines))
            if q-p <= 6 and min(abs(y-r) for r in at) > 2.2:
                for i, surface in enumerate(marks, 1):
                    if abs(value-np.interp(thickness, GUIDE[:, 0], GUIDE[:, i])) < .0012:
                        marks[surface].append((thickness, value))
    out = {}
    for surface, m in marks.items():
        m = np.array(m)
        out[surface] = []
        for t in range(12, 22):
            near = np.abs(m[:, 0]-t) < 1.5
            symbol = np.abs(m[:, 0]-3*np.round(m[:, 0]/3)) < .4                     # the symbols are at 12, 15, 18 and 21%
            use = m[near & ~symbol]
            out[surface].append(float(np.polyval(np.polyfit(use[:, 0]-t, use[:, 1], 2), 0)))
    return out


def tables(path):
    import pymupdf
    document = pymupdf.open(path)
    slopes = faired_slopes(dark(document, SLOPE_PAGE))
    head = "# NACA Report 824 (NTRS 19930090976), "
    first = [head+"Fig. 38(a): the faired lines of lift slope against thickness, four- and five-digit",
             "# sections, at a Reynolds number of 6 million, per degree. Read by ../r824.py.",
             "thickness_percent,slope_smooth,slope_rough"]
    first += [f"{t},{s:.4f},{r:.4f}" for t, s, r in zip(range(12, 22), slopes["smooth"], slopes["rough"])]
    second = [head+"pages 141 to 143: lift against incidence, traced between the symbols. Read by",
              "# ../r824.py. smooth: the curves of 3, 6 and 9 million, which run together. rough: 6 million. rows: scan rows averaged.",
              "section,surface,alpha_deg,lift,rows"]
    for section, (page, x0, y0) in PLOTS.items():
        for surface, points in lift_curves(dark(document, page), x0, y0).items():
            second += [f"{section},{surface},{a:.2f},{c:.4f},{n}" for a, c, n in points]
    return {"r824_slopes.csv": "\n".join(first)+"\n", "r824_lift.csv": "\n".join(second)+"\n"}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("report", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if hashlib.sha256(args.report.read_bytes()).hexdigest() != SHA256:
        sys.exit(f"{args.report} is not the file this script was written for")
    for name, text in tables(args.report).items():
        if args.check:
            if (DATA/name).read_text(encoding="utf-8") != text:
                sys.exit(f"{name} differs from what the report gives")
        else:
            (DATA/name).write_text(text, encoding="utf-8", newline="\n")
        print(name, "agrees" if args.check else "written")


if __name__ == "__main__":
    main()
