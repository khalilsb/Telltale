"""Read the measured section drag of the NACA 4412, 4415 and 4418 from the scan of NACA Report 824, pages 141 to 143.

Each plot of drag against lift has four sets of symbols: smooth at Reynolds numbers of 3, 6 and 9 million (circles, squares, diamonds), and with
standard roughness at 6 million (triangles). SYMBOLS has the place of each one as seen by eye, in pixels of the scan. From there the outline of
the symbol is matched to the scan within 3 pixels, because some lie half over others, and its centre is turned into values between the grid lines beside it, because the paper is not quite straight.
A square of the grid is 37 pixels: 0.1 in lift or 0.001 in drag.

    python r824_drag.py report.pdf [--check] [--overlay FOLDER]

The report and its checksum are those of r824.py, which reads the lift. Reading it needs `pymupdf`. --check fails if the values differ from the
committed table. --overlay draws the symbols found over the scan, to be looked at.
"""
import argparse
import hashlib
from pathlib import Path
import sys

import numpy as np

from r824 import DATA, SHA256, dark

NAME = "r824_drag.csv"
PITCH = 36.95
CORNER = (1900, 620)                                   # the places below are from this pixel
SURFACES = {"circle": ("smooth", 3), "square": ("smooth", 6), "diamond": ("smooth", 9), "triangle": ("rough", 6)}
# Section: page of the file, pixel of zero lift and of zero drag, and the symbols. The axis of lift starts at -1.6, on the page of the 4415 at -1.4.
SYMBOLS = {
    "4412": (143, 658, 967, dict(
        circle=[(405, 542), (492, 628), (561, 675), (641, 701), (726, 703), (811, 716), (879, 711), (967, 711), (1041, 650), (1093, 503), (1148, 364), (1189, 202)],
        square=[(414, 603), (489, 667), (570, 708), (647, 729), (729, 732), (811, 738), (887, 740), (971, 732), (1044, 670), (1115, 566), (1178, 462), (1228, 327)],
        diamond=[(410, 640), (484, 682), (561, 718), (645, 738), (723, 741), (809, 745), (887, 747), (968, 720), (1043, 663), (1118, 593), (1183, 499), (1235, 396)],
        triangle=[(567, 418), (646, 542), (724, 582), (802, 603), (880, 583), (954, 535), (1026, 460), (1087, 330), (1136, 111)])),
    "4415": (144, 598, 1006, dict(
        circle=[(296, 528), (376, 623), (450, 671), (530, 708), (612, 722), (689, 734), (774, 736), (841, 732), (909, 732), (985, 690), (1038, 575), (1088, 391), (1121, 150)],
        square=[(301, 617), (373, 666), (445, 706), (531, 734), (605, 759), (684, 759), (767, 766), (843, 763), (917, 739), (987, 700), (1038, 598), (1110, 493), (1165, 348)],
        diamond=[(369, 690), (444, 731), (525, 757), (603, 765), (681, 774), (763, 775), (838, 769), (921, 747), (989, 711), (1057, 627), (1116, 539), (1169, 426), (1198, 366)],
        triangle=[(449, 384), (520, 523), (596, 577), (673, 611), (752, 610), (823, 590), (893, 528), (964, 442), (1010, 285), (1057, 157)])),
    "4418": (145, 658, 957, dict(
        circle=[(350, 478), (428, 562), (497, 611), (589, 641), (654, 651), (738, 674), (798, 673), (885, 672), (951, 657), (1024, 620), (1086, 570), (1135, 455), (1171, 217)],
        square=[(348, 549), (421, 600), (497, 631), (576, 662), (650, 677), (725, 685), (804, 698), (877, 694), (951, 680), (1024, 643), (1090, 584), (1143, 450), (1195, 296)],
        diamond=[(413, 620), (490, 659), (570, 681), (651, 698), (731, 714), (804, 707), (883, 705), (957, 678), (1029, 633), (1100, 571), (1154, 465)],
        triangle=[(495, 315), (565, 434), (638, 492), (710, 528), (748, 531), (785, 536), (821, 535), (858, 523), (919, 461), (985, 357), (1035, 214)]))}


def outlines(reach=14):
    """Pixels on the outline of each kind of symbol, and just inside it, about its centre: that of the triangle is a third of the way up."""
    y, x = np.mgrid[-reach:reach+1, -reach:reach+1].astype(float)
    size = {"circle": np.hypot(x, y)-8, "square": np.maximum(abs(x), abs(y))-6.5, "diamond": (abs(x)+abs(y)-11)/2**.5,
            "triangle": np.maximum(y-5.5, (abs(x)*2-y-11)/5**.5)}
    return {kind: ((abs(d) < 1.3).astype(float), (d < -2.5).astype(float)) for kind, d in size.items()}


def match(page, kind, at, shapes, reach=14, search=3):
    """The place near `at` where the outline is darkest and its inside lightest, to a fraction of a pixel."""
    ring, inside = shapes[kind]
    score = np.empty((2*search+1, 2*search+1))
    for i, dy in enumerate(range(-search, search+1)):
        for j, dx in enumerate(range(-search, search+1)):
            x, y = at[0]+dx, at[1]+dy
            part = page[y-reach:y+reach+1, x-reach:x+reach+1]
            score[i, j] = (part*ring).sum()/ring.sum()-.5*(part*inside).sum()/inside.sum()
    best = score.max()
    weight = np.maximum(score-(best-.12), 0)
    i, j = np.mgrid[-search:search+1, -search:search+1]
    return at[0]+(weight*j).sum()/weight.sum(), at[1]+(weight*i).sum()/weight.sum(), best


def grid_line(profile, at, reach=5):
    low = int(round(at))-reach
    part = profile[low:low+2*reach+1].astype(float)
    part[part < .6*part.max()] = 0
    return low+(part*np.arange(len(part))).sum()/part.sum()


def value(page, x, y, zero, along):
    """Position over the grid, in squares: of x if `along`, otherwise of y, from the lines on both sides. They are looked for beside the symbol."""
    here, sign = (x, 1) if along else (y, -1)
    k = int(np.floor(sign*(here-zero)/PITCH))
    band = slice(int(y-130), int(y+130)) if along else slice(int(x-130), int(x+130))
    profile = page[band].sum(0) if along else page[:, band].sum(1)
    marks = []
    for n in (k-1, k, k+1, k+2):                                            # four lines, so that one bad line does little
        at = zero+sign*n*PITCH
        if profile[int(at)-5:int(at)+6].max() > 90:                         # none beyond the edge of the plot
            marks.append((n, grid_line(profile, at)))
    if len(marks) < 3:
        raise RuntimeError(f"no grid at {x:.0f}, {y:.0f}")
    n, at = np.array(marks).T
    return float(np.polyfit(at-here, n, 1)[1])


def read(page, x0, y0, symbols):
    shapes, page, rows = outlines(), page.astype(float), []
    for kind, places in symbols.items():
        for px, py in places:
            x, y, score = match(page, kind, (px+CORNER[0], py+CORNER[1]), shapes)
            rows.append((*SURFACES[kind], .1*value(page, x, y, x0+CORNER[0], True), .001*value(page, x, y, y0+CORNER[1], False), kind, x, y, score))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("report", type=Path)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--overlay", type=Path)
    args = parser.parse_args()
    if hashlib.sha256(args.report.read_bytes()).hexdigest() != SHA256:
        sys.exit(f"{args.report} is not the file this script was written for")
    import pymupdf
    document = pymupdf.open(args.report)
    text = ["# NACA Report 824 (NTRS 19930090976), pages 141 to 143: section drag against section lift, one row a symbol. Read by ../r824_drag.py.",
            "# rough: standard roughness, 0.011 in grains over the first 0.08c. The Reynolds number is in millions.",
            "section,surface,reynolds_millions,lift,drag"]
    for section, (number, x0, y0, symbols) in SYMBOLS.items():
        page = dark(document, number)
        rows = read(page, x0, y0, symbols)
        text += [f"{section},{surface},{re},{lift:.3f},{drag:.5f}" for surface, re, lift, drag, *_ in rows]
        low = min(rows, key=lambda r: r[-1])
        print(section, len(rows), f"symbols, weakest match {low[-1]:.2f}: {low[4]} at lift {low[2]:.2f}")
        if args.overlay:
            from PIL import Image, ImageDraw
            image = Image.fromarray(np.where(page, 150, 255).astype(np.uint8)).convert("RGB").crop((*CORNER, CORNER[0]+1300, CORNER[1]+1020))
            draw = ImageDraw.Draw(image)
            colours = {"circle": "blue", "square": "red", "diamond": "green", "triangle": "magenta"}
            for *_, kind, x, y, score in rows:
                u, v = x-CORNER[0], y-CORNER[1]
                draw.line((u-5, v, u+5, v), colours[kind], 2)
                draw.line((u, v-5, u, v+5), colours[kind], 2)
            image.save(args.overlay/f"overlay-{section}.png")
    text = "\n".join(text)+"\n"
    if args.check:
        if (DATA/NAME).read_text(encoding="utf-8") != text:
            sys.exit(f"{NAME} differs from what the report gives")
    else:
        (DATA/NAME).write_text(text, encoding="utf-8", newline="\n")
    print(NAME, "agrees" if args.check else "written")


if __name__ == "__main__":
    main()
