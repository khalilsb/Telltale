"""Read the transition brackets of NLF(1)-0416 from the scans of NASA TP-1861, Fig. 9.

Somers located transition with a microphone connected to one pressure orifice at a
time. Fig. 9 marks, at each lift coefficient, the last orifice where the layer was
still laminar (an open symbol) and the first where it was turbulent (a solid one).
Circles are the upper surface and squares the lower. Transition lies between the two.

The scans in experiment/tp1861/ are the page images embedded in the NTRS PDF
(19810015487, pages 50 to 53), copied without re-encoding. They are about 300 dpi.

Two readers found every symbol by eye, independently, and gave its surface, fill,
orifice and pixel centre. experiment/nlf0416_fig9_symbols.csv holds the result: the
symbols both found alike, and the few that only one reported. This script turns that
table into brackets and checks it against the scans:

1. Axes. The grid has a line every 0.01 in x/c and every 0.02 in cl, about 13.55 px
   apart. The heavier lines every 0.1 in x/c and 0.2 in cl are located in bands across
   the page. The rightmost line that runs the full height is x/c = 1, and the darkest
   row line is cl = 0. A least-squares affine fit of those lines maps pixels to data.
   The fit is then checked on its own: the frame lines at x/c = 0, cl = -1.2 and
   cl = 1.8 must be dark lines within 8 px of where it puts them, so a wrong choice of
   the cl = 0 line, which would shift every cl by a multiple of 0.2 (135 px), fails
   the script. (Shifted by -0.2, the cl = 1.8 search finds the heavy cl = 1.6 grid line,
   but the cl = -1.2 search finds only tick labels.) The scans are not quite linear: the
   frame lines sit up to 3 px (0.0045 in cl, at the top of Fig. 9(d)) from the fit.
2. Position. Every symbol centre must map to within 0.003 of its orifice (Table II)
   in x/c.
3. Fill. Thin grid lines are removed and four templates (open and solid circle and
   square, 29 px across) are matched by normalized cross-correlation. At every symbol
   not marked as overlapping, the template of its own fill must match better than the
   other fill of the same shape.
4. A partial third reading. The same templates are run down the column of every
   orifice. A strong match (0.6 or more) that no listed symbol accounts for fails the
   script. Every solid symbol matches that strongly, but only about half of the open
   ones do, so this catches a missed solid symbol, not reliably a missed open one.
5. Rows. Each solid symbol is paired with the nearest open symbol of its surface that
   is upstream of it and on the same row (within 6 px, about 0.01 in cl). The pair's
   orifices are the bracket, and they must be adjacent. Where one partner is not
   visible, or a symbol was found by only one reader, the bracket assumes the hidden
   partner sits at the adjacent orifice, as it does in every visible row, and is marked
   `uncertain`. Uncertain brackets are listed but not scored.

    python tp1861_fig9.py [--csv nlf0416_transition.csv] [--plot brackets.png] [--check]

--check fails if the brackets differ from the committed table.
"""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from PIL import Image
from scipy import ndimage
from scipy.signal import fftconvolve, find_peaks

DATA = Path(__file__).resolve().parent/"experiment"
SCANS = {"9a": 1e6, "9b": 2e6, "9c": 3e6, "9d": 4e6}
DEVELOPMENT = (2e6, 4e6)
PITCH = 13.55          # px between grid lines, both ways
SYMBOL = 29            # px across a symbol
ROW_MATCH = 6          # px: open and solid symbols of one row
POSITION = .003        # x/c: a symbol centre from its orifice
FRAME = 8              # px: a frame line from where the fit puts it
FRAME_INK = 40         # mean darkness of a frame line (they are 68 to 109; tick labels 12)
UNLISTED = .6          # template match that a listed symbol must account for
LEGEND = (.1, 1.75)    # x/c below and cl above: the legend


def orifices():
    out = {"upper": [], "lower": []}
    with open(DATA/"nlf0416_orifices.csv", encoding="utf-8") as f:
        for row in csv.DictReader(line for line in f if not line.startswith("#")):
            out[row["surface"]].append(float(row["x_over_c"]))
    return out


def scan(figure):
    return np.asarray(Image.open(DATA/"tp1861"/f"fig{figure}.jpeg").convert("L"), float)


def _lines(profile):
    peaks, _ = find_peaks(profile, distance=8, prominence=4)
    return peaks


def _centre(profile, peak):
    lo, hi = peak-3, peak+4
    w = profile[lo:hi]
    return float((np.arange(lo, hi)*w).sum()/w.sum())


def calibrate(gray):
    """col = a0 + a1 x + a2 row and row = b0 + b1 cl + b2 col, with fit residuals in px."""
    ink = 255-gray
    full = ink[450:2350].mean(0)
    peaks = _lines(full)
    strong = peaks[full[peaks] > .5*full[peaks].max()]
    tall = [c for c in strong if (ink[450:2350, c-2:c+3].max(1) > 60).mean() > .9]
    right = max(tall)
    vertical, horizontal = [], []
    for r0 in range(450, 2350, 190):
        profile = ink[r0:r0+190].mean(0)
        peaks = _lines(profile)
        for k in range(11):
            target = right-10*k*PITCH
            j = int(np.argmin(abs(peaks-target)))
            if abs(peaks[j]-target) < 5:
                vertical.append((_centre(profile, peaks[j]), r0+95, 1-.1*k))
    for c0 in range(600, 1950, 150):
        profile = ink[:, c0:c0+150].mean(1)
        peaks = _lines(profile)
        zero = peaks[np.argmax(profile[peaks])]
        for k in range(-6, 10):
            target = zero-10*k*PITCH
            j = int(np.argmin(abs(peaks-target)))
            if abs(peaks[j]-target) < 5:
                horizontal.append((_centre(profile, peaks[j]), c0+75, .2*k))
    v, h = np.array(vertical), np.array(horizontal)
    av = np.column_stack((np.ones(len(v)), v[:, 2], v[:, 1]))
    bh = np.column_stack((np.ones(len(h)), h[:, 2], h[:, 1]))
    # Refit without the lines more than 3 px off the first fit (a symbol or the faired
    # curve on the line, or a neighbouring line taken for it).
    keep_v, keep_h = np.ones(len(v), bool), np.ones(len(h), bool)
    for _ in range(2):
        a = np.linalg.lstsq(av[keep_v], v[keep_v, 0], rcond=None)[0]
        b = np.linalg.lstsq(bh[keep_h], h[keep_h, 0], rcond=None)[0]
        keep_v, keep_h = abs(v[:, 0]-av@a) <= 3, abs(h[:, 0]-bh@b) <= 3
    residual = np.r_[v[keep_v, 0]-av[keep_v]@a, h[keep_h, 0]-bh[keep_h]@b]
    return a, b, dict(lines=int(keep_v.sum()+keep_h.sum()), dropped=int((~keep_v).sum()+(~keep_h).sum()),
                      rms_px=float(np.sqrt(np.mean(residual**2))), max_px=float(abs(residual).max()))


def frame_check(gray, a, b):
    """Distance in px from each frame line the fit predicts to the darkest line near it.

    A frame line too faint to be the frame (a label, or nothing) counts as missing:
    with the cl axis shifted by 0.2 the cl = -1.2 search lands on tick labels.
    """
    ink = 255-gray
    out = {}
    for name, cl in (("cl = 1.8", 1.8), ("cl = -1.2", -1.2)):
        # Right of the legend: on Fig. 9(d) the top frame line is not printed above it.
        rows = [b[0]+b[1]*cl+b[2]*(a[0]+a[1]*x) for x in (.4, .6, .8)]
        r = int(round(np.mean(rows)))
        cols = slice(int(a[0]+a[1]*.3), int(a[0]+a[1]*.95))
        profile = ink[r-20:r+21, cols].mean(1)
        out[name] = abs(int(np.argmax(profile))-20) if profile.max() >= FRAME_INK else 99
    r0, r1 = int(b[0]+b[1]*1.7), int(b[0]+b[1]*-1.1)
    c = int(round(a[0]+a[2]*(r0+r1)/2))
    profile = ink[r0:r1, c-20:c+21].mean(0)
    out["x/c = 0"] = abs(int(np.argmax(profile))-20) if profile.max() >= FRAME_INK else 99
    return out


def to_data(a, b, col, row):
    return (col-a[0]-a[2]*row)/a[1], (row-b[0]-b[2]*col)/b[1]


def templates():
    n = SYMBOL+6
    y, x = np.mgrid[:n, :n]-(n-1)/2
    r, m, big = np.hypot(x, y), np.maximum(abs(x), abs(y)), SYMBOL/2
    return {("open", "circle"): (r <= big) & (r >= big-3), ("solid", "circle"): r <= big,
            ("open", "square"): (m <= big) & (m >= big-3), ("solid", "square"): m <= big}


def correlation(image, template, sums=None):
    """Normalized cross-correlation, the template centred on each pixel. sums, when given,
    are box_sums of the image for a template of this size: the same for every template."""
    t = template.astype(float)
    t -= t.mean()
    num = fftconvolve(image, t[::-1, ::-1], mode="same")
    s1, s2 = sums if sums is not None else box_sums(image, t.shape)
    var = np.maximum(s2-s1*s1/t.size, 1e-9)
    return num/np.sqrt(var*(t*t).sum())


def box_sums(image, shape):
    """Sums of the image and of its square over a box of this shape centred on each pixel."""
    box = np.ones(shape)
    return fftconvolve(image, box, mode="same"), fftconvolve(image*image, box, mode="same")


def marks(gray):
    """Dark marks with thin grid lines taken out."""
    dark = gray < 140
    lines = ndimage.binary_opening(dark, np.ones((45, 1))) | ndimage.binary_opening(dark, np.ones((1, 45)))
    thick = ndimage.binary_dilation(ndimage.binary_opening(dark, np.ones((6, 6))), np.ones((5, 5)))
    return (dark & ~(lines & ~thick)).astype(float)


def symbol_table():
    with open(DATA/"nlf0416_fig9_symbols.csv", encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    for r in rows:
        r["x_over_c"], r["col"], r["row"] = float(r["x_over_c"]), float(r["col"]), float(r["row"])
    return rows


def kind(surface):
    return "circle" if surface == "upper" else "square"


def check_symbols(figure, gray, a, b, holes, listed):
    """Problems found by steps 2 to 4, as text."""
    problems = []
    for s in listed:
        x, _ = to_data(a, b, s["col"], s["row"])
        if abs(x-s["x_over_c"]) > POSITION:
            problems.append(f"{figure} {s['surface']} {s['fill']} at {s['x_over_c']}: centre maps to x/c = {x:.4f}")
    found, shapes = marks(gray), {t.shape for t in templates().values()}
    sums = box_sums(found, *shapes) if len(shapes) == 1 else None
    maps = {k: correlation(found, t, sums) for k, t in templates().items()}
    for s in listed:
        if s["overlap"] == "yes":
            continue
        r, c = int(round(s["row"])), int(round(s["col"]))
        other = "solid" if s["fill"] == "open" else "open"
        own, rival = (max(maps[f, kind(s["surface"])][r-2:r+3, c-2:c+3].max(), 0) for f in (s["fill"], other))
        if own <= rival:
            problems.append(f"{figure} {s['surface']} {s['fill']} at {s['x_over_c']}, row {r}: "
                            f"the {other} template matches better ({rival:.2f} against {own:.2f})")
    for surface in ("upper", "lower"):
        for x in holes[surface]:
            for fill in ("open", "solid"):
                m = maps[fill, kind(surface)]
                rows = np.arange(300, 2450)
                cols = np.round(a[0]+a[1]*x+a[2]*rows).astype(int)
                band = np.stack([m[rows, cols+k] for k in range(-3, 4)])
                for p in find_peaks(band.max(0), distance=15, height=UNLISTED)[0]:
                    row, col = rows[p], cols[p]+int(np.argmax(band[:, p]))-3
                    xx, cl = to_data(a, b, col, row)
                    if xx < LEGEND[0] and cl > LEGEND[1]:
                        continue
                    if not any(np.hypot(s["col"]-col, s["row"]-row) < 10 for s in listed):
                        problems.append(f"{figure}: unlisted {fill} {kind(surface)} match {band.max(0)[p]:.2f} "
                                        f"at x/c {xx:.3f}, cl {cl:.3f}")
    return problems


def brackets(figure, a, b, holes, listed):
    """One row per bracket, upper surface then lower, by falling cl."""
    out = []
    for surface in ("upper", "lower"):
        here = holes[surface]
        mine = [s for s in listed if s["surface"] == surface]
        opened = [s for s in mine if s["fill"] == "open"]
        used = set()

        def row(laminar, turbulent, cl, uncertain, note):
            k, j = here.index(laminar), here.index(turbulent)
            if j != k+1:
                raise SystemExit(f"{figure} {surface} cl {cl:.3f}: orifices {laminar} and {turbulent} are not adjacent")
            out.append(dict(reynolds=SCANS[figure], figure=figure, surface=surface, cl=round(cl, 3),
                            x_last_laminar=laminar, x_first_turbulent=turbulent,
                            reading="uncertain" if uncertain else "firm", note=note))

        def cl_of(s):
            return to_data(a, b, s["col"], s["row"])[1]

        for s in (s for s in mine if s["fill"] == "solid"):
            partners = [o for o in opened if abs(o["row"]-s["row"]) <= ROW_MATCH and o["x_over_c"] < s["x_over_c"]]
            if partners:
                o = max(partners, key=lambda o: o["x_over_c"])
                used.add(id(o))
                one = "one" in (o["reading"], s["reading"])
                row(o["x_over_c"], s["x_over_c"], (cl_of(o)+cl_of(s))/2, one,
                    "a symbol of this row was found by one reader only" if one else "")
            elif s["reading"] == "both":
                row(here[here.index(s["x_over_c"])-1], s["x_over_c"], cl_of(s), True, "laminar symbol not visible")
        for o in opened:
            if id(o) not in used and o["reading"] == "both":
                row(o["x_over_c"], here[here.index(o["x_over_c"])+1], cl_of(o), True, "turbulent symbol not visible")
    out.sort(key=lambda r: (r["surface"] != "upper", -r["cl"]))
    return out


FIELDS = ("reynolds", "figure", "surface", "cl", "x_last_laminar", "x_first_turbulent", "reading", "set", "note")


def table(rows):
    lines = ["# Transition brackets of NLF(1)-0416, NASA TP-1861 Fig. 9, M = 0.10, free transition.",
             "# Written by ../tp1861_fig9.py from nlf0416_fig9_symbols.csv and the scans in tp1861/.",
             "# x_last_laminar and x_first_turbulent are Table II orifices; transition lies between them.",
             "# reading = uncertain: a partner is hidden or was seen by one reader only. Not scored.",
             ",".join(FIELDS)]
    for r in rows:
        r = dict(r, set="development" if r["reynolds"] in DEVELOPMENT else "held_back")
        lines.append(",".join([f"{r['reynolds']:.0f}", r["figure"], r["surface"], f"{r['cl']:.3f}",
                               f"{r['x_last_laminar']:.6f}", f"{r['x_first_turbulent']:.6f}", r["reading"], r["set"],
                               f'"{r["note"]}"' if r["note"] else ""]))
    return "\n".join(lines)+"\n"


def plot(readings, path):
    import _aeroflow  # noqa: F401
    from aeroflow import plotting
    plt = plotting.pyplot()
    fig, axes = plt.subplots(2, 2, figsize=(11, 13))
    for ax, (figure, r) in zip(axes.flat, readings.items()):
        a, b = r["a"], r["b"]
        corners = [(x, cl) for x in (-.02, 1.02) for cl in (-1.25, 1.85)]
        cols = [a[0]+a[1]*x for x, _ in corners]
        rows = [b[0]+b[1]*cl for _, cl in corners]
        c0, c1, r0, r1 = int(min(cols)), int(max(cols)), int(min(rows)), int(max(rows))
        ax.imshow(r["gray"][r0:r1, c0:c1], cmap="gray", extent=(c0, c1, r1, r0), vmin=0, vmax=255, alpha=.55)
        for row in r["rows"]:
            ys = b[0]+b[1]*row["cl"]
            xs = [a[0]+a[1]*row[k]+a[2]*ys for k in ("x_last_laminar", "x_first_turbulent")]
            colour = plotting.BLUE if row["surface"] == "upper" else plotting.ORANGE
            ax.plot(xs, [ys, ys], color=colour, lw=3, alpha=.9, ls="-" if row["reading"] == "firm" else ":")
        held = "held back" if SCANS[figure] not in DEVELOPMENT else "development"
        ax.set_title(f"Fig. 9({figure[1]}), R = {SCANS[figure]/1e6:.0f} million, {held}", fontsize=10)
        ax.set_xticks([a[0]+a[1]*x for x in np.linspace(0, 1, 6)], [f"{x:.1f}" for x in np.linspace(0, 1, 6)])
        ax.set_yticks([b[0]+b[1]*cl for cl in np.arange(-1.2, 1.81, .6)],
                      [f"{cl:.1f}" for cl in np.arange(-1.2, 1.81, .6)])
        ax.set_xlabel("x/c")
        ax.set_ylabel("cl")
    handles = [plt.Line2D([], [], color=plotting.BLUE, lw=3, label="upper surface bracket"),
               plt.Line2D([], [], color=plotting.ORANGE, lw=3, label="lower surface bracket"),
               plt.Line2D([], [], color=plotting.MUTED, lw=3, ls=":", label="uncertain (not scored)")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, .03, 1, 1))
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    holes, listed = orifices(), symbol_table()
    readings, problems, rows = {}, [], []
    for figure in SCANS:
        gray = scan(figure)
        a, b, fit = calibrate(gray)
        print(f"Fig. 9({figure[1]}): {fit['lines']} grid lines fitted to {fit['rms_px']:.2f} px rms, "
              f"{fit['max_px']:.2f} px at most ({fit['dropped']} dropped)")
        frame = frame_check(gray, a, b)
        print(f"  frame lines found {', '.join(f'{k}: {v} px' for k, v in frame.items())} from the fit")
        if fit["lines"] < 150 or fit["dropped"] > 10 or max(frame.values()) > FRAME:
            problems.append(f"{figure}: axis calibration {fit}, frame {frame}")
        mine = [s for s in listed if s["figure"] == figure]
        problems += check_symbols(figure, gray, a, b, holes, mine)
        found = brackets(figure, a, b, holes, mine)
        rows += found
        readings[figure] = dict(a=a, b=b, gray=gray, rows=found)
        firm = sum(r["reading"] == "firm" for r in found)
        print(f"  {len(mine)} symbols, {len(found)} brackets ({firm} firm)")
    text = table(rows)
    for p in problems:
        print("PROBLEM", p)
    if args.csv:
        args.csv.write_text(text, encoding="utf-8", newline="\n")
    if args.plot:
        plot(readings, args.plot)
    if args.check:
        # cl is rounded to 0.001, so a decoder that moves the calibration a little
        # can change its last digit. Everything else must match exactly.
        def parsed(t):
            return [line.split(",") for line in t.splitlines() if line and not line.startswith("#")]
        old, new = parsed((DATA/"nlf0416_transition.csv").read_text(encoding="utf-8")), parsed(text)
        same = len(old) == len(new) and old[0] == new[0] and all(
            p[:3]+p[4:] == q[:3]+q[4:] and abs(float(p[3])-float(q[3])) <= .002 for p, q in zip(old[1:], new[1:]))
        if not same:
            print("the committed nlf0416_transition.csv differs from this reading")
            problems.append("table")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
