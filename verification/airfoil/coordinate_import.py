"""Check imported coordinate files against exact flows, and the nose against its formula.

Kármán–Trefftz sections are written out like a published coordinate file: few
points, rounded, with no point at the nose. After the import they are solved
and compared with their exact flow. NACA sections then show how much the
result depends on the number of panels, and that cambered files with an open
trailing edge, closed on import, carry the lift of the built-in closed section.
"""
import argparse
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import coordinates, plotting
from aeroflow.checks import check
from karman_trefftz import SECTIONS, SHIFTS, solve

ALPHA = 5.


def sampled(section, count, digits):
    """Points as a file would give them, scaled to unit chord."""
    t = np.linspace(0, 2*math.pi, count)
    z = section.z(t[1:-1])
    z = np.r_[2, z, 2]
    return np.round(np.column_stack(((z.real+2)/4, z.imag/4)), digits)


def write_file(path, pts, digits):
    path.write_text("section\n"+"".join(f"{x:.{digits}f} {y:.{digits}f}\n" for x, y in pts), encoding="utf-8")


def imported(exe, root, name, section, **options):
    placement = options.pop("placement", "shifted")
    case = coordinates.case(section, name, alpha=ALPHA, **options)
    case["grid"]["translation_fraction"] = SHIFTS[placement]
    result, diag, surface = solve(exe, root, name, case)
    pts = np.array(case["geometry"]["points"])
    rows = np.array([[float(r["x"])-diag["center"][0], float(r["y"])-diag["center"][1], float(r["cp"])]
                     for r in surface])
    return dict(result["coefficients"], gamma=diag["circulation"]), pts, rows


class Exact:
    """Exact pressure of a Kármán–Trefftz section at points near its wall, with unit chord."""

    def __init__(self, section, alpha):
        self.t = np.linspace(0, 2*math.pi, 20001)[1:-1]
        self.z = (section.z(self.t)+2)/4
        self.cp = section.cp(self.t, alpha)
        self.gamma = section.circulation(alpha)/4

    def __call__(self, x, y):
        """Pressure at the nearest wall point, and the distance to the wall."""
        out = np.empty((len(x), 2))
        for k, q in enumerate(x+1j*y):
            near = int(np.argmin(abs(self.z-q)))
            best = None
            for j in (near-1, near):
                if not 0 <= j < len(self.z)-1:
                    continue
                edge = self.z[j+1]-self.z[j]
                f = min(1., max(0., ((q-self.z[j])*edge.conjugate()).real/abs(edge)**2))
                d = abs(self.z[j]+f*edge-q)
                if best is None or d < best[1]:
                    best = (1-f)*self.cp[j]+f*self.cp[j+1], d
            out[k] = best
        return out.T


def compare(exe, root, label, count, digits, cells=320):
    """Write a file with `count` points, import it, solve it and measure the errors."""
    name, section = f"{label}-{count}-{digits}-{cells}", SECTIONS[label]
    path = root/f"{name}.dat"
    write_file(path, sampled(section, count, digits), digits)
    foil = coordinates.load(path)
    loads, pts, rows = imported(exe, root, name, foil, cells=cells)
    exact = Exact(section, math.radians(ALPHA))
    cp, _ = exact(rows[:, 0], rows[:, 1])
    _, off = exact(*pts[1:].T)
    length = np.hypot(*(np.roll(pts, -1, axis=0)-pts).T)
    body = (rows[:, 0] > .02) & (rows[:, 0] < .95)
    rms = lambda mask: float(np.sqrt(np.sum((length*(rows[:, 2]-cp)**2)[mask])/length[mask].sum()))
    return dict(off=float(off.max()), gamma=loads["gamma"]/exact.gamma-1, body=rms(body), nose=rms(rows[:, 0] < .02),
                drag=loads["drag_pressure"], rows=rows, exact=cp, pts=pts, file=sampled(section, count, digits))


def experiment(exe, root):
    for count, digits, gamma, pressure, shape in ((121, 6, 2.5e-3, 2e-3, 2e-6), (61, 4, 8e-3, 5e-3, 1e-4)):
        for label in SECTIONS:
            row = compare(exe, root, label, count, digits)
            name = f"{label} 16° section from {count} points, {digits} decimals, 320², shifted, 5°"
            check(f"{name}: distance of the panels from the true wall, chords", row["off"], below=shape)
            check(f"{name}: circulation, relative", row["gamma"], below=gamma)
            check(f"{name}: Cp RMS error from 2% to 95% chord", row["body"], below=pressure)
            check(f"{name}: Cp RMS error over the first 2% of chord", row["nose"], below=.02)
            check(f"{name}: pressure drag, exact 0", row["drag"], below=1e-3)
    # The nose fit uses three wall points. Their spacing must not matter.
    foil = coordinates.load("naca0012")
    runs = {}
    for panels, placement in ((256, "shifted"), (2048, "shifted"), (2048, "shifted-2")):
        loads, _, rows = imported(exe, root, f"naca0012-{panels}-{placement}", foil, cells=160, panels=panels,
                                  placement=placement)
        runs[panels, placement] = loads["lift"], rows[:, 2].min()
    base = runs[2048, "shifted"]
    for k, what, limit in ((0, "lift", 1e-3), (1, "lowest Cp", 5e-3)):
        check(f"NACA 0012, 160², 5°: change in {what}, 256 to 2048 panels", runs[256, "shifted"][k]-base[k], below=limit)
        check(f"NACA 0012, 160², 5°: change in {what}, another grid position", runs[2048, "shifted-2"][k]-base[k])
    # Files with thickness laid across the mean line: the upper end lies downstream of the lower one (#56).
    for code in ("2412", "4415", "6412"):
        path = root/f"open-{code}.dat"
        write_file(path, coordinates.naca4(code, 60, closed=False), 6)
        foil, built_in = coordinates.load(path, close=True), coordinates.load(f"naca{code}")
        lift, expected = (imported(exe, root, f"{name}-{code}", section)[0]["lift"]
                          for name, section in (("closed", foil), ("built-in", built_in)))
        check(f"NACA {code} file with an open trailing edge, closed on import, 320², 5°: lift / built-in section - 1",
              lift/expected-1, below=5e-3)


def plot(exe, root, path):
    plt = plotting.pyplot()
    fig, (nose, cp, bars) = plt.subplots(1, 3, figsize=(14, 4.2), layout="constrained")
    fig.suptitle("Importing coordinate files: a section with exact flow, 16° trailing edge, 5°, 320²")
    files = ((121, 6), (61, 6), (61, 4))
    rows = {(label, f): compare(exe, root, label, *f) for label in SECTIONS for f in files}
    worst = rows["cambered", (61, 4)]
    z = Exact(SECTIONS["cambered"], math.radians(ALPHA)).z
    nose.plot(z.real, z.imag, color=plotting.MUTED, lw=4, alpha=.35, label="True wall")
    nose.plot(*worst["pts"].T, color=plotting.BLUE, lw=1.2, label="Imported panels")
    nose.plot(*worst["file"].T, "o", ms=5, color=plotting.ORANGE, label="Points in the file")
    nose.set(xlim=(-.005, .08), ylim=(-.045, .055), aspect="equal", xlabel="x/c", ylabel="y/c",
             title="Nose, 61 points with 4 decimals")
    nose.legend(frameon=False, loc="center right")
    half = len(worst["rows"])//2
    for part, color, name in ((slice(0, half), plotting.BLUE, "Upper"), (slice(half, None), plotting.ORANGE, "Lower")):
        cp.plot(worst["rows"][part, 0], worst["rows"][part, 2], color=color, label=name)
        cp.plot(worst["rows"][part, 0], worst["exact"][part], color=plotting.INK, lw=1, ls="--",
                label="Exact" if color == plotting.ORANGE else None)
    cp.invert_yaxis()
    cp.set(xlabel="x/c", ylabel="Pressure coefficient", title="Surface pressure from the same file")
    cp.legend(frameon=False)
    x = np.arange(len(files))
    for k, (label, color) in enumerate(zip(SECTIONS, (plotting.TEAL, plotting.PURPLE))):
        for j, (key, hatch) in enumerate((("gamma", None), ("body", "//"))):
            values = [abs(rows[label, f][key]) for f in files]
            what = "circulation, relative" if key == "gamma" else "Cp, RMS"
            bars.bar(x+(2*k+j-1.5)*.2, values, .18, color=color, alpha=1 if hatch is None else .45, hatch=hatch,
                     label=f"{label.capitalize()}: {what}")
    bars.set_xticks(x, [f"{n} points\n{d} decimals" for n, d in files])
    bars.set(ylabel="Error", title="Error against the file's detail")
    bars.legend(frameon=False, fontsize=8)
    bars.grid(axis="y")
    plotting.save(fig, path)


def plot_sections(exe, root, path):
    plt = plotting.pyplot()
    fig, (shape, cp) = plt.subplots(2, 1, figsize=(8, 6.4), layout="constrained", sharex=True, height_ratios=(1, 2.4))
    fig.suptitle("Three built-in sections at 4°, inviscid")
    for name, color in (("naca0012", plotting.BLUE), ("naca2412", plotting.ORANGE), ("naca4412", plotting.TEAL)):
        case = coordinates.case(coordinates.load(name), name, alpha=4.)
        result, _, surface = solve(exe, root, f"{name}-sections", case)
        pts = np.array(case["geometry"]["points"])
        label = f"NACA {name[4:]}, lift coefficient {result['coefficients']['lift']:.2f}"
        shape.plot(*np.vstack((pts, pts[:1])).T, color=color, lw=1.5)
        cp.plot([float(r["x"])+.5 for r in surface], [float(r["cp"]) for r in surface], color=color, label=label)
    shape.set(aspect="equal", ylabel="y/c")
    cp.invert_yaxis()
    cp.set(xlabel="x/c", ylabel="Pressure coefficient")
    cp.legend(frameon=False)
    cp.grid()
    plotting.save(fig, path)


def plot_closing(path):
    """The tail of an open file closed by moving its points in y only, and as the import does it."""
    plt = plotting.pyplot()
    code = "4415"
    file = coordinates.naca4(code, 200, closed=False)
    built_in = coordinates.naca4(code, 200)
    tail = (file[0]+file[-1])/2
    ramp = np.clip(file[:, 0]-file[:, 0].min(), 0, 1)*np.where(np.arange(len(file)) <= len(file)//2, -1, 1)
    y_only = file+np.column_stack((np.zeros(len(file)), ramp*(file[0, 1]-file[-1, 1])/2))
    foil = coordinates.Section(file, close=True)
    closed = foil.spline(np.linspace(0, foil.spline.s[-1], 20001))+tail
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained", sharex=True, sharey=True)
    fig.suptitle(f"The last 1% of a NACA {code} file with an open trailing edge")
    for ax, loop, title in ((axes[0], np.vstack((tail, y_only[1:-1], tail)), "Moved in y only: the upper side hooks back"),
                            (axes[1], closed, "As imported: both sides also meet in x")):
        ax.plot(*built_in.T, color=plotting.MUTED, lw=4, alpha=.35, label="Built-in closed section")
        ax.plot(*file.T, "o", color=plotting.ORANGE, ms=4, label="Points in the file")
        ax.plot(*loop.T, color=plotting.BLUE, lw=1.5, label="Closed")
        ax.set(xlim=(.99, 1.0006), ylim=(-.0022, .0052), xlabel="x/c", title=title)
        ax.grid(alpha=.3)
    axes[0].set_ylabel("y/c")
    axes[1].legend(frameon=False, loc="upper right")
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--plot-sections", type=Path)
    parser.add_argument("--plot-closing", type=Path)
    args = parser.parse_args()
    exe = args.executable.resolve()
    with TemporaryDirectory() as tmp:
        if args.plot:
            plot(exe, Path(tmp), args.plot)
        if args.plot_sections:
            plot_sections(exe, Path(tmp), args.plot_sections)
        if args.plot_closing:
            plot_closing(args.plot_closing)
        if not (args.plot or args.plot_sections or args.plot_closing):
            experiment(exe, Path(tmp))
