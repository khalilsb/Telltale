"""The lift slope of the coupled section beside XFOIL's, and the equation at the trailing edge that sets them apart (#105).

Without layers the two codes give the same slope. With layers the model's is steeper, by more than the limit on all four
sections. One term accounts for it: at a sharp edge XFOIL leaves the wake's sources out of the condition that the flow just
inside the edge is at rest. This compares the slopes, repeats the model without that term and XFOIL without that equation, and
holds both forms of the equation against exact flows with blowing and wake sources. xfoil-slope-limits.md has the limits and says which were set
before what had been seen. XFOIL's results are tables that xfoil_reference.py wrote; XFOIL itself is not run.

    python section_xfoil.py aero-verify [--csv table.csv] [--plot fig.png]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import checks, plotting
from aeroflow.panel import Panels
from aeroflow.parallel import workers
from section_slope import LADSON, TRIP, table
from xfoil_reference import CODES, LAYERS_AT, OPENED, SCORED, incidences

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"airfoil"))
from edge_sources import ALPHA, CHORD, SECTIONS, WAKE, Displaced, layers  # noqa: E402
from karman_trefftz import Section  # noqa: E402

BARE, SLOPE = .002, .02                                # xfoil-slope-limits.md
EXACT_LIFT, EXACT_SPEED, RATIO, INSIDE = 1e-3, .02, 2., .01
# Ahead of the edge, on its bisector / chord. The nearest is five times as far in as the point of the edge equation itself,
# where the speed is zero by construction.
DEPTHS = np.geomspace(2e-3, .1, 20)
# The slope is over the incidences at which both codes converged in the first run, whatever else another compiler finds.
SLOPE_OVER = {code: incidences(code) for code in CODES} | {"4418": (-4., -3., -2., -1.)}
STANDARD, FINE, COARSE = (.004, 40), (.002, 240), (.006, 40)   # shortest panel at the edge / side, wake intervals
# The slopes with layers that missed their limit in the first run (12b18bd), with its values, model over XFOIL - 1.
KNOWN_UNMET = {f"Beside XFOIL, NACA {code}: slope with layers over XFOIL's - 1": value
               for code, value in (("0012", .0206), ("4412", .0235), ("4415", .0446), ("4418", .1079))}
KNOWN_DRIFT = .005                                     # as in section_slope.py


def call(verify, mode, item):
    done = subprocess.run([verify, mode], input=json.dumps(item), capture_output=True, text=True, timeout=900)
    if done.returncode:
        raise RuntimeError(f"{mode}: {done.stderr}")
    return json.loads(done.stdout)


def couple(verify, code, grid, alpha, feels=True):
    """The coupled section at one incidence. `feels`: the wake's sources count in the equation at the edge."""
    return call(verify, "--coupled-section", dict(
        camber=int(code[0])/100, position=.4, thickness=int(code[2:])/100, reynolds=6e6, alpha=[alpha], tail=grid[0],
        wake_intervals=grid[1], edge_feels_wake=feels, **TRIP))[0]


def displaced(verify, nodes, alpha, wall, wake, feels=True, length=.5):
    """The outer flow with these sources: speeds at the nodes and along the wake, and the lift."""
    return call(verify, "--displaced-section", dict(points=nodes, wake_length=length, wake_intervals=len(wake), edge_feels_wake=feels,
                                                    loads=[dict(alpha=alpha, wall=list(wall), wake=list(wake))]))[0]


def line(lift, over):
    """(slope per degree, angle of zero lift) by least squares over these incidences; none if one of them is missing."""
    if not set(over) <= set(lift):
        return None, None
    slope, intercept = np.polyfit(over, [lift[a] for a in over], 1)
    return float(slope), float(-intercept/slope)


def slope(lift, over):
    return line(lift, over)[0]


# ---------------------------------------------------------------- XFOIL's tables

def xfoil_lift():
    """{(section, critical N): {(gap at the edge, (panels, density)): (last panel, {incidence: lift})}}"""
    out = {}
    for r in table("xfoil_lift.csv"):
        grids = out.setdefault((r["section"], int(r["critical_n"])), {})
        grids.setdefault((float(r["gap"]), (int(r["n"]), float(r["t"]))), (float(r["last_panel"]), {}))[1][float(r["alpha"])] = float(r["lift"])
    return out


def xfoil_layers():
    """{section: (wall, wake)}, each with columns s, x, speed, displacement thickness, shape. The speed is negative on the
    lower side."""
    out, rows = {}, table("xfoil_layers.csv")
    for code in CODES:
        mine = np.array([[float(r[k]) for k in ("s", "x", "speed", "delta_star", "shape")] for r in rows if r["section"] == code])
        end = int(np.flatnonzero((mine[:, 1] > .9999) & (mine[:, 0] > 1.5))[0])
        out[code] = mine[:end+1], mine[end+1:]
    return out


def as_sources(wall, wake, nodes, length=.5, intervals=40):
    """XFOIL's mass defect as the model's blowing and wake sources: its growth over each panel and interval."""
    z = np.array(nodes)
    arc = np.r_[0, np.cumsum(np.hypot(*np.diff(z, axis=0).T))]
    # With this sign the defect rises along the whole contour, through zero at the stagnation point.
    mass = -wall[:, 2]*wall[:, 3]
    at = np.interp(arc, wall[:, 0]*arc[-1]/wall[-1, 0], mass)
    behind, defect = wake[:, 0]-wall[-1, 0], wake[:, 2]*wake[:, 3]
    ends = length*np.arange(intervals+1)/intervals
    along = np.interp(ends, np.r_[0, behind[1:]], np.r_[mass[-1]-mass[0], defect[1:]])
    return np.diff(at)/np.diff(arc), np.diff(along)*intervals/length


# ---------------------------------------------------------------- the flow inside the body

def speed_inside(nodes, alpha, gamma, wall, wake, length=.5):
    """Speed on the bisector at DEPTHS ahead of the edge, from python/aeroflow/panel.py, which shares no code with the solver."""
    panels = Panels(np.array(nodes)[:-1])
    ends = panels.z[0]-panels.bisector*length*np.arange(len(wake)+1)/len(wake)
    parts = list(zip(ends[:-1], ends[1:], wake))
    return np.array([abs(panels.velocity(panels.z[0]+d*panels.bisector, np.array(gamma), alpha, wall=np.array(wall), wake=parts)) for d in DEPTHS])


# ---------------------------------------------------------------- exact flows

def against_exact(verify, name):
    """{feels: (error of the lift, largest error of the mean speed on the two panels at the edge)}"""
    body = Displaced(Section(*SECTIONS[name]), 256, turned=True)
    wall, wake, height = layers(body)["wall and wake"]
    circulation, speed = body.flow(wall, wake, height)
    nodes = np.column_stack((body.points.real, body.points.imag)).tolist()
    out = {}
    for feels in (True, False):
        got = displaced(verify, nodes, math.degrees(ALPHA), wall, wake, feels, WAKE*CHORD)
        gamma = np.array(got["wall"])
        error = -(gamma[:-1]+gamma[1:])/2-speed
        out[feels] = got["lift"]/(2*circulation)-1, float(max(abs(error[0]), abs(error[-1])))
    return out


# ---------------------------------------------------------------- the comparison

def run(verify):
    """{(section, (tail, intervals), feels): {incidence: row}} and the exact flows."""
    wanted = [(c, STANDARD, True, a) for c in CODES for a in incidences(c)]
    wanted += [(c, FINE, True, a) for c in CODES[:3] for a in incidences(c)]
    wanted += [(c, g, False, a) for c in CODES[:3] for g in (COARSE, STANDARD, FINE) for a in incidences(c)]
    wanted += [("4418", STANDARD, False, a) for a in incidences("4418")]
    with ThreadPoolExecutor(workers(len(wanted))) as pool:
        exact = {name: pool.submit(against_exact, verify, name) for name in SECTIONS}
        found = list(pool.map(lambda w: couple(verify, w[0], w[1], w[3], w[2]), wanted))
        exact = {name: v.result() for name, v in exact.items()}
    out = {}
    for (code, grid, feels, a), row in zip(wanted, found):
        out.setdefault((code, grid, feels), {})[a] = row
    return out, exact


def last_panel(row):
    return math.dist(*row["nodes"][:2])


def compare(verify, found, exact):
    """The rows of the table, the speeds that the figure needs, and the limits that are not met."""
    rows, profiles, failures = [], {}, []

    def check(name, value, **limits):
        known = KNOWN_UNMET.get(name)
        try:
            checks.check(name, value, known_unmet=known is not None, **limits)
        except AssertionError as error:
            failures.append(str(error))
        if known is not None and abs(value-known) > KNOWN_DRIFT:
            failures.append(f"{name}: {value:.6g}, and {known:.6g} in the first run")

    theirs, their_layers = xfoil_lift(), xfoil_layers()
    faired = {int(r["thickness_percent"]): (float(r["slope_smooth"]), float(r["slope_rough"])) for r in table("r824_slopes.csv")}
    closed = 0., SCORED
    for code in CODES:
        label, measured = f"Beside XFOIL, NACA {code}", LADSON if code == "0012" else faired[int(code[2:])][0]
        over = SLOPE_OVER[code]
        mine = {a: r["lift"] for a, r in found[code, STANDARD, True].items() if r["converged"]}
        bare = {a: r["lift_one_way"] for a, r in found[code, STANDARD, True].items()}
        _, scored = theirs[code, 25][closed]
        check(f"{label}: incidences at which both converge, of 5", float(len(set(mine) & set(scored))), above=2.5)
        if not set(over) <= set(mine):
            failures.append(f"{label}: the model converges at {sorted(mine)} degrees only, and the slope is over {over}")
            continue
        (model, zero), (xfoil, their_zero), every = line(mine, over), line(scored, over), sorted(bare)
        check(f"{label}: slope without layers over XFOIL's - 1", slope(bare, every)/slope(theirs[code, 0][closed][1], every)-1, below=BARE)
        check(f"{label}: slope with layers over XFOIL's - 1", model/xfoil-1, below=SLOPE)
        check(f"{label}: slope with layers over XFOIL's with a critical N of 9 - 1", model/slope(theirs[code, 9][closed][1], over)-1)
        check(f"{label}: slope with layers over the measured one - 1", model/measured-1)
        check(f"{label}: angle of zero lift, degrees", zero)
        check(f"{label}: angle of zero lift of XFOIL, degrees", their_zero)
        if code != "0012":
            check(f"{label}: XFOIL's slope over the measured rough one - 1", xfoil/faired[int(code[2:])][1]-1)
        rows.append(dict(section=code, code="model", last_panel=last_panel(found[code, STANDARD, True][over[0]]), slope=model,
                         over_measured=model/measured-1, over_xfoil=model/xfoil-1, converged=len(mine)))

        # XFOIL as its panel at the edge shrinks. Every slope is over the same incidences.
        spread, by_panel = [], []
        for (gap, grid), (last, lift) in sorted(theirs[code, 25].items(), key=lambda v: -v[1][0]):
            value, plain = slope(lift, over), slope(theirs[code, 0][gap, grid][1], every)
            if gap or value is None:
                continue
            by_panel.append((last, value))
            spread.append((plain, value))
            check(f"{label}: XFOIL's slope over the measured one - 1, last panel {last:.5f}c", value/measured-1)
            rows.append(dict(section=code, code="XFOIL", last_panel=last, slope=value, over_measured=value/measured-1,
                             slope_no_layers=plain, converged=len(lift)))
        plain = [p for p, _ in spread]
        check(f"{label}: spread of XFOIL's slope without layers over the same panels", max(plain)/min(plain)-1)
        check(f"{label}: slope with layers over XFOIL's with its shortest last panel - 1", model/spread[-1][1]-1)

        # XFOIL with its edge opened, so that it drops its equation for a sharp edge.
        moved = []
        for gap, grid in OPENED:
            last, lift = theirs[code, 25][gap, grid]
            value, plain = slope(lift, over), slope(theirs[code, 0][gap, grid][1], every)
            if value is None:
                continue
            name = f"{label}: XFOIL with its edge opened by {gap:g}c, last panel {last:.5f}c"
            check(f"{name}: the model's slope over its slope - 1", model/value-1)
            moved.append(abs(plain/slope(theirs[code, 0][0., grid][1], every)-1))
            rows.append(dict(section=code, code="XFOIL, edge opened", gap=gap, last_panel=last, slope=value, over_measured=value/measured-1,
                             slope_no_layers=plain, converged=len(lift)))
        check(f"{label}: largest change of XFOIL's slope without layers when its edge is opened", max(moved))

        for (c, grid, feels), answers in found.items():
            if c != code or (grid, feels) == (STANDARD, True):
                continue
            lift = {a: r["lift"] for a, r in answers.items() if r["converged"]}
            name = f"{label}: {'' if feels else 'the wake left out at the edge, '}tail {grid[0]:g}, {grid[1]} intervals"
            check(f"{name}: incidences that converge, of 5", float(len(lift)))
            value = slope(lift, over)
            if value is None:
                continue
            last = last_panel(answers[over[0]])
            check(f"{name}: slope over the model's - 1", value/model-1)
            check(f"{name}: slope over XFOIL's scored one - 1", value/xfoil-1)
            if not feels:
                there = np.interp(math.log(last), *zip(*sorted((math.log(h), v) for h, v in by_panel)))
                check(f"{name}: slope over XFOIL's at the same last panel - 1", value/there-1)
            rows.append(dict(section=code, code="model" if feels else "model, wake left out", last_panel=last, slope=value,
                             over_measured=value/measured-1, over_xfoil=value/xfoil-1, converged=len(lift)))

        # At one incidence: the speed at the edge itself, and the flow inside the body.
        alpha = LAYERS_AT[code]
        wall, wake = their_layers[code]
        nodes = found[code, STANDARD, True][alpha]["nodes"]
        blowing, sources = as_sources(wall, wake, nodes)
        at = f"{label}, {alpha:g} degrees"
        check(f"{at}: XFOIL's speed at the edge", wall[0, 2])
        for feels in (True, False):
            how = "" if feels else ", the wake left out"
            given = displaced(verify, nodes[:-1], alpha, blowing, sources, feels)
            check(f"{at}: speed at the edge with XFOIL's displacement{how}", given["wall"][0])
            check(f"{at}: lift with XFOIL's displacement over XFOIL's - 1{how}", given["lift"]/scored[alpha]-1)
            r = found[code, STANDARD, feels][alpha]
            if not r["converged"]:
                if feels:
                    failures.append(f"{at}: the model does not converge")
                continue
            flow = displaced(verify, nodes[:-1], alpha, r["wall"], r["wake"], feels)
            inside = float(speed_inside(nodes, alpha, flow["wall"], r["wall"], r["wake"]).max())
            check(f"{at}: largest speed inside the body near the edge{how}", inside, **(dict(below=INSIDE) if feels else {}))
            check(f"{at}: shape factor at the edge, upper side, less XFOIL's{how}", r["upper"]["shape"][-1]-wall[0, 4])
            profiles[code, feels] = flow

    for name, errors in exact.items():
        label = f"Edge equation against the exact flow, {name}"
        (lift, speed), (lift_without, speed_without) = errors[True], errors[False]
        check(f"{label}: lift over the exact one - 1", lift, below=EXACT_LIFT)
        check(f"{label}: largest error of the speed on the two panels at the edge", speed, below=EXACT_SPEED)
        check(f"{label}: lift over the exact one - 1, the wake left out", lift_without)
        check(f"{label}: largest error of the speed on the two panels at the edge, the wake left out", speed_without)
        check(f"{label}: the second error of the speed over the first", speed_without/speed, above=RATIO)
        rows.append(dict(section=name, code="exact flow", speed_error=speed, speed_error_wake_left_out=speed_without, lift_error=lift,
                         lift_error_wake_left_out=lift_without))
    return rows, profiles, failures


COLUMNS = ("section", "code", "gap", "last_panel", "slope", "over_measured", "over_xfoil", "slope_no_layers", "converged", "speed_error",
           "speed_error_wake_left_out", "lift_error", "lift_error_wake_left_out")


def write(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(COLUMNS)
        for r in rows:
            out.writerow(["" if r.get(k) is None else f"{r[k]:g}" if k == "gap" else f"{r[k]:.5f}" if isinstance(r[k], float) else r[k] for k in COLUMNS])


def plot(path, rows, found, profiles):
    plt = plotting.pyplot()
    fig = plt.figure(figsize=(13.5, 8.6), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=(1, 1.1))
    opened = "XFOIL, edge opened", plotting.PURPLE, "D", "XFOIL with its edge opened by 0.00011 chords"
    series = (("XFOIL", plotting.ORANGE, "o", "XFOIL"), ("model", plotting.BLUE, "s", "Model"),
              ("model, wake left out", plotting.TEAL, "^", "Model with the wake left out at the edge, as in XFOIL"))
    for k, (ax, code) in enumerate(zip(top.subplots(1, 4, sharey=True), CODES)):
        for name, color, marker, _ in (*series, opened):
            p = sorted((r["last_panel"], 100*r["over_measured"]) for r in rows
                       if r["section"] == code and r["code"] == name and r.get("gap") in (None, 1.1e-4))
            if p:
                ax.plot(*zip(*p), marker, ls="-", ms=6, color=color)
        ax.axhline(0, color=plotting.INK, lw=.8)
        ax.set(xscale="log", title=f"NACA {code}", xlabel="Last panel at the edge / chord", xlim=(4e-4, 1.6e-2))
        ax.grid(True, axis="y")
        if k == 0:
            ax.set_ylabel("Lift slope above the measured one (%)")
    left, right = bottom.subplots(1, 2)
    wall, wake = xfoil_layers()["0012"]
    near = np.flatnonzero((wall[:, 2] > 0) & (wall[:, 1] > .94))[::-1]
    left.plot(np.r_[wall[near, 1], wake[1:, 1]], np.r_[wall[near, 2], wake[1:, 2]], "o-", ms=5, color=plotting.ORANGE, label=series[0][3])
    for feels, (_, color, marker, label) in ((True, series[1]), (False, series[2])):
        if ("0012", feels) not in profiles:
            continue
        flow = profiles["0012", feels]
        nodes = np.array(found["0012", STANDARD, feels][LAYERS_AT["0012"]]["nodes"])
        ahead = np.flatnonzero((nodes[:, 0] > .94) & (np.arange(len(nodes)) < len(nodes)//2))[::-1]
        middles = 1+.5*(np.arange(40)+.5)/40
        left.plot(np.r_[nodes[ahead, 0], middles], np.r_[np.array(flow["wall"])[ahead], flow["wake"]], marker+"-", ms=5, color=color, label=label)
    left.axvline(1, color=plotting.INK, lw=.8, ls=":")
    left.set(xlim=(.95, 1.06), ylim=(.83, .96), xlabel="x / chord", ylabel="Speed / free stream",
             title="NACA 0012 at 2°: speed on the upper side, across the edge and along the wake")
    left.grid(True)
    exact = [r for r in rows if r["code"] == "exact flow"]
    at = np.arange(len(exact))
    for shift, key, (_, color, _, _) in ((-.2, "speed_error", series[1]), (.2, "speed_error_wake_left_out", series[2])):
        bars = right.bar(at+shift, [r[key] for r in exact], width=.36, color=color)
        right.bar_label(bars, fmt="%.3f", fontsize=8, padding=2)
    right.set_xticks(at, [r["section"] for r in exact], fontsize=8)
    right.set(ylabel="Error of the speed / free stream", title="The two panels at the edge against exact flows with given sources")
    right.set_yticks(np.arange(0, .021, .005))
    right.margins(y=.12)
    right.grid(True, axis="y")
    left.plot([], [], opened[2]+"-", ms=6, color=opened[1], label=opened[3])
    handles, names = left.get_legend_handles_labels()
    bottom.legend(handles, names, loc="outside lower center", ncols=4, frameon=False)
    plotting.save(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("verify", type=Path, help="aero-verify")
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--plot", type=Path)
    args = parser.parse_args()
    verify = str(args.verify.resolve())
    found, exact = run(verify)
    rows, profiles, failures = compare(verify, found, exact)
    for r in rows:
        print("  ".join(f"{k} {v:.5g}" if isinstance(v, float) else f"{k} {v}" for k, v in r.items() if v is not None))
    if args.csv:
        write(args.csv, rows)
    if args.plot:
        plot(args.plot, rows, found, profiles)
    if failures:
        raise AssertionError("\n".join(failures))


if __name__ == "__main__":
    main()
