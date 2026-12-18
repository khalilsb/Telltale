"""Check lift and wall speed at a trailing edge of finite angle with displacement sources (#27).

A boundary layer acts on the outer flow as blowing through the wall and as sources along the
wake. Both are strongest at the trailing edge, where the Kutta condition and the wall speed
are fitted. On a Kármán–Trefftz section the flow with such sources is still known exactly:
map the section to its circle, where a source has an image and the Kutta condition is a
condition at one point.

The drooped section's walls both leave its trailing edge above the chord line, so it is solved
turned about its trailing edge (`frame: trailing_edge_bisector`, #54). Its wake then leaves the
edge along the bisector of the two walls, and the wake heights are measured from that line; the
exact sources are placed there too.

    python edge_sources.py aero-solve [--csv table.csv] [--plot fig.png]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import records
from aeroflow.checks import check
from aeroflow.parallel import run_all, workers
from karman_trefftz import SHIFTS, Section, base_case

ALPHA = math.radians(5)
CHORD = 4.
TAIL = .004                   # panel length at the trailing edge, over the side's length
WAKE, INTERVALS = .5, 20      # wake length over chord, and its intervals
GAUSS, WEIGHTS = np.polynomial.legendre.leggauss(8)
SECTIONS = {"16° edge": (16., .1, 0.), "16° edge, cambered": (16., .1, .05), "1° edge": (1., .1, 0.),
            "6° edge, drooped 12°": (6., .12, .12)}
TURNED = {"6° edge, drooped 12°"}  # solved in the trailing-edge frame
FITS = ("focal_nose", "focal_edges")
KINDS = ("none", "wall", "wall and wake", "tilted wake")


def graded(a, b, ends):
    """Points and weights on [a, b], crowded towards its ends for a logarithm there."""
    u, w = (GAUSS+1)/2, WEIGHTS/2
    half = (b-a)/2
    if ends == "both":
        return np.r_[a+half*u**3, b-half*u**3], np.r_[w*half*3*u**2, w*half*3*u**2]
    return a+(b-a)*u**3, w*(b-a)*3*u**2


class Displaced:
    """Exact flow about a section with wall blowing and wake sources."""

    def __init__(self, section, count=512, turned=False):
        self.section = section
        fine = np.linspace(0, 2*math.pi, 80001)
        z = section.z(fine)
        arc = np.r_[0, np.cumsum(abs(np.diff(z)))]
        nose = np.interp(section.nose, fine, arc)
        step = (1-np.cos(np.linspace(0, math.pi, count//2+1)))/2
        first = 1+int(np.argmax(np.diff(step) >= TAIL))
        step = np.r_[np.linspace(0, step[first], 1+round(step[first]/TAIL)), step[first+1:]]
        upper, lower = step*nose, arc[-1]-step*(arc[-1]-nose)
        self.t = np.interp(np.r_[upper, lower[::-1][1:]], arc, fine)
        self.t[0], self.t[-1] = 0., 2*math.pi
        z = section.z(self.t)
        z[0] = z[-1] = z[0].real
        z[len(step)-1] = z[len(step)-1].real
        self.points, self.length = z[:-1], abs(np.diff(z))
        self.nose = len(step)-1
        self.upper = np.arange(len(self.points)) < self.nose
        self.edge = z[0].real
        # The solver's wake leaves along +x of the frame it solves in: here turned by `self.turn`
        # about the trailing edge, as src/airfoil.cpp turns it, so that the walls' bisector points along -x.
        self.turned, self.turn = turned, 0.
        if turned:
            walls = sum((p-self.edge)/abs(p-self.edge) for p in (self.points[1], self.points[-1]))
            self.turn = -np.angle(-walls)
        middle = np.r_[0, np.cumsum(self.length)]
        middle = (middle[1:]+middle[:-1])/2
        self.distance = np.where(self.upper, middle, self.length.sum()-middle)/CHORD

    def sources(self, wall, wake, height):
        """Places in the circle plane and strengths. Wake sources carry a second place, their image.

        `height` is the wake's y / chord at the end of each interval."""
        sec, places, images, strengths = self.section, [], [], []
        for p in np.flatnonzero(wall):
            t, w = graded(self.t[p], self.t[p+1], "both")
            speed = abs(sec.z(t+1e-6)-sec.z(t-1e-6))/2e-6
            m = wall[p]*speed*w
            places.append(sec.circle(t)-sec.c)
            images.append(places[-1])
            strengths.append(m*wall[p]*self.length[p]/m.sum())
        ds = WAKE*CHORD/max(len(wake), 1)
        start, back = complex(self.edge), np.exp(-1j*self.turn)
        for v, y in zip(wake, height):
            rise = CHORD*y-start.imag
            end = start+complex(math.sqrt(ds**2-rise**2), rise)
            x, w = graded(0, ds, "start")
            q = self.inverse(self.edge+(start+(end-start)*x/ds-self.edge)*back)-sec.c
            start = end
            places.append(q)
            images.append(sec.radius**2/np.conj(q))
            strengths.append(v*w)
        return (np.concatenate(places), np.concatenate(images), np.concatenate(strengths)) if places else (np.zeros(0),)*3

    def inverse(self, z):
        """The points of the circle plane that map to z outside the section."""
        sec = self.section
        raw = z/sec.k-sec.shift
        s = ((raw-sec.n)/(raw+sec.n))**(1/sec.n)
        q = (1+s)/(1-s)
        assert np.allclose(sec.k*(sec.raw(q)+sec.shift), z)
        return q

    def flow(self, wall, wake, height):
        """Circulation, and the mean speed along each panel in contour order."""
        sec = self.section
        q, image, m = self.sources(wall, wake, height)
        radius, edge = sec.radius, 1-sec.c
        # Everything in units of the section: the circle is magnified by k.
        rate = sec.k*(np.exp(-1j*ALPHA)-radius**2*np.exp(1j*ALPHA)/edge**2)
        rate += np.sum(m/(2*math.pi)*(1/(edge-q)+1/(edge-image)-1/edge))
        circulation = (2j*math.pi*edge*rate).real
        # Potential at the panel ends. The wall angle runs on, so the circulation part is single-valued here.
        w = sec.circle(self.t)-sec.c
        phi = (sec.k*(w*np.exp(-1j*ALPHA)+radius**2*np.exp(1j*ALPHA)/w)).real-circulation*(self.t-sec.beta)/(2*math.pi)
        for k in range(len(w)):
            phi[k] += np.sum(m/(2*math.pi)*(np.log(abs(w[k]-q))+np.log(abs(w[k]-image))-math.log(radius)))
        return circulation, np.diff(phi)/self.length


def layers(body):
    """Blowing like that of a coupled airfoil: it peaks at the edge, and the wake takes some back.

    A straight wake hardly changes the lift. The tilted one, with sources of one strength, does."""
    d = body.distance
    wall = np.where(body.upper, .055, .022)*np.exp(-d/.05)
    x = (np.arange(INTERVALS)+.5)*WAKE/INTERVALS
    flat = [0.]*INTERVALS
    return {"none": (0*wall, [], []), "wall": (wall, [], []), "wall and wake": (wall, list(-.045*np.exp(-x/.05)), flat),
            "tilted wake": (0*wall, [.1]*INTERVALS, list(.2*(np.arange(INTERVALS)+1)*WAKE/INTERVALS))}


def run(exe, root, body, label, cells, placement, wall, wake, height):
    """Circulation, and the wall speed of each of FITS, from one solve.

    The fit only reads the wall speed from the solved potential, so the first is the
    case's fit and the others come as extra columns of surface.csv."""
    case = base_case(cells, SHIFTS[placement], math.degrees(ALPHA))
    case["reference"].update(length=CHORD, area=CHORD)
    case["geometry"] = dict(kind="airfoil_points", center=[0, 0], wall_tag="wall",
                            points=[[float(p.real), float(p.imag)] for p in body.points])
    case["solver"].update(wall_velocity_fit=FITS[0], extra_wall_velocity_fits=list(FITS[1:]))
    if body.turned:
        case["geometry"].update(nose_index=int(body.nose), frame="trailing_edge_bisector")
    if np.any(wall):
        case["wall_normal_speed"] = wall.tolist()
    if wake:
        case["wake"]["displacement"] = dict(length_over_c=WAKE, decay_length_over_c=.05, normal_speed=wake, y_over_c=height)
        case["boundary_layer"] = dict(method="one_way_fixed_trip", trip_x_over_c=.05)
    config, out = root/f"{label}.json", root/label
    config.write_text(json.dumps(dict(case, case_id=label)), encoding="utf-8")
    done = subprocess.run([exe, "--case", config, "--out", out], capture_output=True, text=True)
    # A wake needs a boundary layer in the case. Here only the outer flow matters, so the layer may fail.
    if not (out/"surface.csv").exists():
        raise RuntimeError(f"{label}: {done.stdout} {done.stderr}")
    diagnostics = json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))
    rows = records(out/"surface.csv")
    columns = ["tangential_speed"]+[f"tangential_speed_{fit}" for fit in FITS[1:]]
    return diagnostics["circulation"], {fit: np.array([float(r[column]) for r in rows]) for fit, column in zip(FITS, columns)}


def compare(exe, root, grids=(160, 320)):
    rows, curves = [], {}
    jobs = []
    for name, parameters in SECTIONS.items():
        body = Displaced(Section(*parameters), turned=name in TURNED)
        for kind, (wall, wake, height) in layers(body).items():
            exact = body.flow(wall, wake, height)
            for cells in grids:
                for placement in SHIFTS:
                    jobs.append((name, body, kind, wall, wake, height, exact, cells, placement))

    def one(job):
        name, body, kind, wall, wake, height, _, cells, placement = job
        label = f"{list(SECTIONS).index(name)}-{kind.replace(' ', '-')}-{cells}-{placement}"
        return run(exe, root, body, label, cells, placement, wall, wake, height)

    # The longest test: it reserves 8, so that it does not set the length of a parallel run.
    with ThreadPoolExecutor(workers(len(jobs), 8)) as pool:
        results = run_all(pool, one, jobs, cost=lambda job: job[7])
    for (name, body, kind, _, _, _, (circulation, speed), cells, placement), (found, speeds) in zip(jobs, results):
        for fit in FITS:
            wall_speed = speeds[fit]
            error = abs(wall_speed-speed)
            near, last = body.distance < .05, body.distance < TAIL
            rows.append(dict(section=name, sources=kind, cells=cells, placement=placement, fit=fit,
                             circulation=found, exact_circulation=circulation, relative_error=found/circulation-1,
                             speed_error_edge_panels=error[last].max(), speed_error_last_5_percent=error[near].max(),
                             speed_rms_last_5_percent=float(np.sqrt(np.mean(error[near]**2)))))
            curves[name, kind, cells, placement, fit] = body, wall_speed, speed
    return rows, curves


def record(rows):
    for name in SECTIONS:
        for kind in KINDS:
            for cells in sorted({r["cells"] for r in rows}):
                some = [r for r in rows if (r["section"], r["sources"], r["cells"]) == (name, kind, cells)]
                label = f"Sources at the trailing edge, {name}, {kind}, {cells} cells"
                check(f"{label}: largest relative error in circulation",
                      max(abs(r["relative_error"]) for r in some), below=.005)
                for fit in FITS:
                    worst = max(r["speed_error_last_5_percent"] for r in some if r["fit"] == fit)
                    check(f"{label}: largest wall-speed error over the last 5% of chord, {fit}", worst,
                          **({"below": .02} if fit == "focal_edges" else {}))


def plot(rows, curves, path):
    plt = plotting.pyplot()
    fig, (left, middle, right) = plt.subplots(1, 3, figsize=(14, 4.6), layout="constrained")
    names = {"focal_nose": ("focal_nose (default)", plotting.ORANGE, "o"), "focal_edges": ("focal_edges", plotting.BLUE, "D")}
    section, kind = "16° edge", "wall and wake"
    body, _, exact = curves[section, kind, 320, "shifted", "focal_edges"]
    on = body.upper & (body.distance < .12)
    x = 100*body.distance[on]
    left.plot(x, -exact[on], color=plotting.INK, label="Exact")
    for fit, (name, color, mark) in names.items():
        left.plot(x, -curves[section, kind, 320, "shifted", fit][1][on], mark, ms=3.5, color=color, label=name)
        for cells, line in ((160, "--"), (320, "-")):
            _, found, exact = curves[section, kind, cells, "shifted", fit]
            middle.semilogy(x, 100*abs(found-exact)[on], line, color=color, lw=1.4, label=f"{name}, {cells}²")
    left.set(xlabel="Distance from the trailing edge (% chord)", ylabel="Wall speed / free stream",
             title="Upper side, blowing on the wall and wake, 320²")
    middle.set(xlabel="Distance from the trailing edge (% chord)", ylabel="Error in wall speed (% of free stream)",
               title="The error on two grids")
    for k, name in enumerate(SECTIONS):
        for j, sources in enumerate(KINDS):
            for cells, filled in ((160, False), (320, True)):
                some = [100*abs(r["relative_error"]) for r in rows if r["fit"] == "focal_edges"
                        and (r["section"], r["sources"], r["cells"]) == (name, sources, cells)]
                color = plotting.SERIES[k]
                right.plot([j+.2*(k-1)+(.05 if filled else -.05)]*len(some), some, "o", ms=5, color=color,
                           mfc=color if filled else "white", label=name if filled and j == 0 else None)
    right.set(xticks=range(4), xticklabels=("No sources", "Wall", "Wall and wake", "Tilted wake"), ylabel="Error in circulation (%)",
              title="Circulation: open 160², filled 320²", ylim=(0, None))
    for ax in (left, middle, right):
        ax.grid(True)
        ax.legend(frameon=False, fontsize=8)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("solve", type=Path, help="aero-solve")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as scratch:
        rows, curves = compare(args.solve.resolve(), Path(scratch))
    for r in rows:
        print(f"{r['section']:20} {r['sources']:14} {r['cells']} {r['placement']:10} {r['fit']:12} "
              f"circulation {100*r['relative_error']:+.3f}%  speed: edge panels {r['speed_error_edge_panels']:.4f}, "
              f"last 5% {r['speed_error_last_5_percent']:.4f}, rms {r['speed_rms_last_5_percent']:.4f}")
    if args.csv:
        with args.csv.open("w", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            out.writeheader()
            out.writerows([{k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows])
    if args.plot:
        plot(rows, curves, args.plot)
    record(rows)


if __name__ == "__main__":
    main()
