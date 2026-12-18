"""Predicted transition on cut-cell wall speeds against exact wall speeds (#16, step 4).

The envelope method runs on the edge speed the solver puts at each boundary-layer
station. This study measures how far the cut-cell wall-speed error moves N and the
onset, on three grids and two grid placements (more with --extended), for three
sections whose flow is known exactly:

- the Joukowski airfoil of `free-transition.json` (1 degree, Re = 4 million);
- the symmetric and the cambered Kármán–Trefftz sections of
  `verification/airfoil/karman_trefftz.py` (16 degree trailing edge), at the same
  incidence and Reynolds number.

Reference: N(s) from the exact edge speed on 20,000 stations, through
`aero-verify --envelope`. Each run is replayed the same way on its own stations
and edge speeds, so N at the reference onset is exact for that run's input.

Limits, frozen before the first study run (in the commit that added this file):

- |N - N_crit| at the reference onset s_N is below 0.1 on the fine grid
  (320² Joukowski, 480² Kármán–Trefftz), at both placements, on each side, at
  every pass/fail stride (1 and 2 for Joukowski, 1 for Kármán–Trefftz).
- On the fine grid the spread in N between the placements is no larger than the
  change in N from the coarse grid (240²) to the fine one, or 0.01 when that
  change is smaller (10% of the N limit, so two effects at the sampling floor are
  not compared).
- The reference margin, N at laminar separation minus N_crit, is at least 1 on
  every side. A run or reference side with margin below 0.3 is `marginal` and is
  kept out of pass/fail.
- Observed order over three grids, the onset shift Δs with dN/ds at the onset,
  the stagnation-point shift, the race between amplification and separation, and
  the count of stations with λ > 0.1 or outside the shape table are recorded
  with no limit.

Added after the frozen run, without changing a limit: the frozen run's unmet
limits are kept in KNOWN_UNMET; a side whose limits must be skipped as marginal
now fails the script, since the reference margins turned out to be 5.6 or more.

s is measured from each run's own stagnation point. The stagnation-point shift is
reported separately.

    python transition_prediction.py aero-solve aero-verify [--quick | --extended] [--plot fig.png]
        [--plot-resolution fig.png] [--csv table.csv]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.checks import check, order
from aeroflow.parallel import workers

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"verification/airfoil"))
from karman_trefftz import SHIFTS, Section, base_case  # noqa: E402

N_CRITICAL = 9.
LIMIT_N = 0.1
SPREAD_FLOOR = 0.01
MARGINAL = 0.3
REFERENCE_MARGIN = 1.
STATIONS = 20000
REYNOLDS = 4e6
ALPHA_DEG = 1.
PLACEMENTS = ("centered", "shifted")
SIDES = ("upper", "lower")

STUDY = {
    "joukowski": dict(label="Joukowski", grids=(160, 240, 320), coarse=240, fine=320, strides=(1, 2)),
    "kt-symmetric": dict(label="Kármán–Trefftz, symmetric", grids=(240, 320, 480), coarse=240, fine=480,
                         strides=(1,)),
    "kt-cambered": dict(label="Kármán–Trefftz, cambered", grids=(240, 320, 480), coarse=240, fine=480,
                        strides=(1,)),
}
QUICK = {"joukowski": dict(grids=(240,), strides=(1,)), "kt-symmetric": dict(grids=(240,), strides=(1,))}

# The frozen run did not meet these limits, with these values. They stay as frozen.
# The script fails if another limit is not met, if one of these becomes met, or if
# one of these values moves by more than KNOWN_DRIFT.
KNOWN_UNMET = {
    "Joukowski, lower, stride 1, 320² shifted: |N - N_crit| at the reference onset": -0.130246,
    "Joukowski, lower, stride 2, 320² shifted: |N - N_crit| at the reference onset": -0.132319,
    "Kármán–Trefftz, cambered, upper, stride 1, 480²: N spread between placements, limit max(grid change, 0.01)":
        0.0519717,
}
KNOWN_DRIFT = 0.01
# Added after the frozen run, with --extended, recorded without limits: a third
# placement on every grid and finer grids, at stride 1, to see how the error falls
# with resolution. They take about 8 minutes more, so only the figures run them.
EXTRA_PLACEMENT = "shifted-2"
EXTENDED = {"joukowski": (480, 640), "kt-symmetric": (640,), "kt-cambered": (640,)}


def envelope(verify, payload):
    proc = subprocess.run([str(verify), "--envelope"], input=json.dumps(payload), capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    return json.loads(proc.stdout)


# Exact flows. Each gives the signed tangential speed along the contour, which
# starts at the trailing edge and runs over the upper side, as the solver's does.

class Joukowski:
    def __init__(self):
        self.case = json.loads((ROOT/"verification/joukowski/free-transition.json").read_text(encoding="utf-8"))
        geom = self.case["geometry"]
        assert geom["map_scale"] == 1
        self.offset, self.panels = geom["circle_offset"], geom["panels"]
        self.alpha = math.radians(self.case["freestream"]["angle_of_attack_deg"])
        self.chord = self.case["reference"]["length"]
        assert self.case["freestream"]["angle_of_attack_deg"] == ALPHA_DEG

    def circle(self, t):
        return (1+self.offset)*np.exp(1j*t)-self.offset

    def z(self, t):
        q = self.circle(t)
        return q+1/q

    def signed(self, t):
        return -2*(np.sin(t-self.alpha)+np.sin(self.alpha))/abs(1-1/self.circle(t)**2)

    def stagnation(self):
        return math.pi+2*self.alpha

    def trailing_speed(self):
        return math.cos(self.alpha)/(1+self.offset)

    def vertices(self):
        t = np.linspace(0., 2*math.pi, self.panels+1)
        return t, self.z(t)

    def case_for(self, cells, placement, stride):
        case = json.loads(json.dumps(self.case))
        del case["boundary_layer"]["trip_x_over_c"]
        case["grid"] = dict(cells=[cells, cells], translation_fraction=SHIFTS[placement])
        case["boundary_layer"]["station_stride"] = stride
        case["boundary_layer"]["transition"]["at_laminar_separation"] = "transition"
        return case


class KarmanTrefftz:
    def __init__(self, camber):
        self.section = Section(16., camber=camber)
        self.alpha = math.radians(ALPHA_DEG)
        self.chord, self.panels = 4., 1024

    def z(self, t):
        return self.section.z(t)

    def signed(self, t):
        sec = self.section
        q = sec.circle(t)
        w = q-sec.c
        gamma = 4*math.pi*sec.radius*math.sin(self.alpha+sec.beta)
        flow = np.exp(-1j*self.alpha)-sec.radius**2*np.exp(1j*self.alpha)/w**2+1j*gamma/(2*math.pi*w)
        r = (q-1)/(q+1)
        slope = 4*sec.n**2*r**(sec.n-1)/(q+1)**2/(1-r**sec.n)**2
        # Tangential component along increasing circle angle; the map keeps orientation.
        return np.sign(np.real(flow*1j*w/abs(w)))*abs(flow/slope)

    def stagnation(self):
        lo, hi = self.section.nose-.5, self.section.nose+.5
        assert self.signed(lo) < 0 < self.signed(hi)
        for _ in range(100):
            mid = (lo+hi)/2
            lo, hi = (mid, hi) if self.signed(mid) < 0 else (lo, mid)
        return (lo+hi)/2

    def trailing_speed(self):
        return 0.     # a finite trailing-edge angle is a stagnation point

    def vertices(self):
        sec, n = self.section, self.panels
        t = np.r_[np.linspace(0, sec.nose, n//2+1), np.linspace(sec.nose, 2*math.pi, n//2+1)[1:]]
        return t, self.z(t)

    def case_for(self, cells, placement, stride):
        pts, _ = self.section.points(self.panels)
        case = base_case(cells, SHIFTS[placement], ALPHA_DEG)
        case["reference"].update(length=self.chord, area=self.chord)
        case["geometry"] = dict(kind="airfoil_points", center=[0, 0], points=pts, wall_tag="wall")
        flow = case["freestream"]
        flow["dynamic_viscosity"] = flow["density"]*flow["speed"]*self.chord/REYNOLDS
        case["boundary_layer"] = dict(method="one_way_transition", transition_length_over_c=0.01,
                                      station_stride=stride,
                                      transition=dict(n_critical=N_CRITICAL, amplification_shape="falkner_skan_wedge",
                                                      at_laminar_separation="transition"))
        return case


def flows():
    return {"joukowski": Joukowski(), "kt-symmetric": KarmanTrefftz(0.), "kt-cambered": KarmanTrefftz(.05)}


def contour_arc(flow, t0, t1, n=STATIONS):
    z = flow.z(np.linspace(t0, t1, n+1))
    return float(np.sum(abs(np.diff(z))))


def dense_branches(flow):
    """Exact edge speed on STATIONS intervals of circle angle, from stagnation to the trailing edge."""
    ts = flow.stagnation()
    out = {}
    for side, end in (("upper", 0.), ("lower", 2*math.pi)):
        t = np.linspace(ts, end, STATIONS+1)
        s = np.r_[0., np.cumsum(abs(np.diff(flow.z(t))))]
        u = np.r_[0., abs(flow.signed(t[1:-1])), flow.trailing_speed()]
        if u[-1] == 0:      # the laminar march stops at separation well before this point
            s, u = s[:-1], u[:-1]
        out[side] = (s, u)
    return out


def panel_branches(flow, stride):
    """Exact speed at the solver's own stations: panel midpoints, every stride, and the
    trailing edge, with stagnation interpolated as airfoil_edges does. At the trailing edge
    the speed continues the last two stations in a straight line, as airfoil_trip_edges does."""
    t, z = flow.vertices()
    n = len(t)-1
    lengths = abs(np.diff(z))
    edges = np.r_[0., np.cumsum(lengths)]
    index = np.arange(n)
    keep = np.minimum(index, n-1-index) % stride == 0
    centers = ((edges[1:]+edges[:-1])/2)[keep]
    values = flow.signed((t[1:]+t[:-1])/2)[keep]
    cut = np.flatnonzero(values >= 0)[0]
    stag = np.interp(0., values[cut-1:cut+1], centers[cut-1:cut+1])
    def close(s, u, end):
        line = u[-1]+(u[-1]-u[-2])*(end-s[-1])/(s[-1]-s[-2])
        return np.r_[s, end], np.r_[u, line if line > 0 else u[-1]]
    upper = close(np.r_[0., stag-centers[:cut][::-1]], np.r_[0., -values[:cut][::-1]], stag)
    lower = close(np.r_[0., centers[cut:]-stag], np.r_[0., values[cut:]], edges[-1]-stag)
    return {"upper": upper, "lower": lower}


def nu_of(flow):
    return flow.chord/REYNOLDS


def reference(verify, flow):
    """N(s) on the exact edge speed: onset, slope at the onset, separation and margin."""
    out = {}
    nu = nu_of(flow)
    for side, (s, u) in dense_branches(flow).items():
        r = envelope(verify, dict(stations=s.tolist(), speed=u.tolist(), kinematic_viscosity=nu))
        assert r["s_critical"] is not None and r["separated"]
        s_n, s_sep = r["s_critical"], r["states"][-1]["s"]
        h = 1e-4*flow.chord
        slope = envelope(verify, dict(stations=s.tolist(), speed=u.tolist(), kinematic_viscosity=nu,
                                      at=[s_n-h, s_n+h]))["at"]
        probes = np.linspace(0., s_n, 241)[1:]
        n_probe = envelope(verify, dict(stations=s.tolist(), speed=u.tolist(), kinematic_viscosity=nu,
                                        at=probes.tolist()))["at"]
        out[side] = dict(s_n=s_n, s_sep=s_sep, margin=r["n_end"]-N_CRITICAL, slope=(slope[1]-slope[0])/(2*h),
                         probes=probes, n=np.array(n_probe))
    return out


def replay(verify, flow, s, u, ref, ends_at_separation=False):
    """Run the envelope on one branch's stations and edge speeds.

    A branch from a one_way_thwaites run ends at the separation point Thwaites found;
    whether the replay detects it again there is rounding, so it counts as separated.
    """
    nu = nu_of(flow)
    payload = dict(stations=list(map(float, s)), speed=list(map(float, u)), kinematic_viscosity=nu)
    r = envelope(verify, payload)
    r["separated"] = r["separated"] or ends_at_separation
    end = r["states"][-1]["s"]
    probes = ref["probes"][ref["probes"] <= end]
    at = envelope(verify, dict(payload, at=[ref["s_n"]]+probes.tolist()))["at"] if ref["s_n"] <= end else None
    stop = r["s_critical"] if r["s_critical"] is not None else end
    lam = [p["lambda"] for p in r["states"] if p["s"] <= stop]
    clamps = envelope(verify, {"lambda": lam})["clamp"]
    first = "amplification" if r["s_critical"] is not None else "laminar_separation" if r["separated"] else "none"
    return dict(s_critical=r["s_critical"], separated=r["separated"], s_end=end,
                margin=r["n_end"]-N_CRITICAL if r["separated"] else math.inf,
                n_at_reference=None if at is None else at[0],
                probes=probes, n=None if at is None else np.array(at[1:]), first=first,
                lambda_above=sum(x > .1 for x in lam), outside_table=sum(c != 0 for c in clamps))


def solve(solve_exe, folder, name, case):
    path = folder/f"{name}.json"
    out = folder/name
    case = dict(case, case_id=name)
    path.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([str(solve_exe), "--case", str(path), "--out", str(out)], capture_output=True, text=True)
    result = json.loads((out/"result.json").read_text(encoding="utf-8"))
    status = "converged" if proc.returncode == 0 else f"failed: {result.get('failure', {}).get('message')}"
    edges = "transition"
    if not (out/"boundary_layer.csv").exists():
        edges = "thwaites rerun"
        # The edge speeds do not depend on the layer method in a one-way run; Thwaites
        # writes them up to laminar separation, which lies past the reference onset.
        layer = dict(method="one_way_thwaites", station_stride=case["boundary_layer"]["station_stride"])
        thwaites = dict(case, case_id=name+"-edges", boundary_layer=layer)
        path = folder/f"{name}-edges.json"
        path.write_text(json.dumps(thwaites), encoding="utf-8")
        subprocess.run([str(solve_exe), "--case", str(path), "--out", str(folder/(name+"-edges"))], check=True,
                       capture_output=True)
        out = folder/(name+"-edges")
    rows = list(csv.DictReader(open(out/"boundary_layer.csv", encoding="utf-8", newline="")))
    meta = json.loads((out/"boundary_layer.json").read_text(encoding="utf-8"))
    plan = folder/name/"transition.json"
    plan = json.loads(plan.read_text(encoding="utf-8")) if plan.exists() else None
    branches = {}
    for side in SIDES:
        branch = [r for r in rows if r["branch"] == side]
        branches[side] = (np.array([float(r["s"]) for r in branch]), np.array([float(r["edge_speed"]) for r in branch]))
    if edges != "transition":
        assert all(meta[side]["termination"] == "separation_criterion" for side in SIDES), meta
    return dict(status=status, edges=edges, branches=branches, stagnation=meta["stagnation_contour_arc"], plan=plan)


def campaign(solve_exe, verify, folder, quick, extended=False):
    all_flows = flows()
    study = {k: dict(STUDY[k], **QUICK[k]) for k in QUICK} if quick else STUDY
    jobs = [(key, n, p, k) for key, spec in study.items() for n in spec["grids"] for p in PLACEMENTS
            for k in spec["strides"]]
    if extended and not quick:
        jobs += [(key, n, EXTRA_PLACEMENT, 1) for key, spec in study.items() for n in spec["grids"]]
        jobs += [(key, n, p, 1) for key in study for n in EXTENDED[key] for p in (*PLACEMENTS, EXTRA_PLACEMENT)]
    with ThreadPoolExecutor(workers(len(jobs), 3)) as pool:
        # The finest grids first; at equal grids the cambered section, whose runs stop and run again.
        pending = {job: pool.submit(solve, solve_exe, folder, "-".join(map(str, job)),
                                    all_flows[job[0]].case_for(job[1], job[2], job[3]))
                   for job in sorted(jobs, key=lambda job: (-job[1], job[0] != "kt-cambered"))}
        refs = {key: reference(verify, all_flows[key]) for key in study}
        # The replays are short runs of aero-verify; they too share the pool, and are read in order below.
        sampled = {(key, side, k): pool.submit(replay, verify, all_flows[key], *panel_branches(all_flows[key], k)[side],
                                               refs[key][side])
                   for key, spec in study.items() for side in SIDES for k in spec["strides"]}
        runs = {job: pending[job].result() for job in jobs}
        replays = {(job, side): pool.submit(replay, verify, all_flows[job[0]], *run["branches"][side], refs[job[0]][side],
                                            run["edges"] != "transition")
                   for job, run in runs.items() for side in SIDES}
    records = []
    for key, spec in study.items():
        flow, ref = all_flows[key], refs[key]
        c = flow.chord
        exact_stag = contour_arc(flow, 0., flow.stagnation())
        for side in SIDES:
            check(f"{spec['label']}, {side}: reference margin N(separation) - N_crit", ref[side]["margin"],
                  above=REFERENCE_MARGIN)
            check(f"{spec['label']}, {side}: reference onset s_N/c", ref[side]["s_n"]/c)
            for k in spec["strides"]:
                check(f"{spec['label']}, {side}, stride {k}: exact speed at the solver's stations, N error at s_N",
                      sampled[key, side, k].result()["n_at_reference"]-N_CRITICAL)
        for (key2, n, p, k), run in runs.items():
            if key2 != key:
                continue
            for side in SIDES:
                r = replays[(key2, n, p, k), side].result()
                # A run that stops writes transition.json first; it must hold both onsets.
                assert run["plan"] is not None or run["status"] == "converged", (key, n, p, k, run["status"])
                plan = run["plan"][side] if run["plan"] else None
                if plan and plan["predicted_transition_s_over_c"] is not None:
                    # The replay is the solver's own envelope on the same input.
                    assert abs(r["s_critical"]/c-plan["predicted_transition_s_over_c"]) < 1e-12
                if plan and run["edges"] != "transition" and plan["amplification_at_laminar_separation"] is not None:
                    assert abs(r["margin"]+N_CRITICAL-plan["amplification_at_laminar_separation"]) < 1e-9
                marginal = ref[side]["margin"] < MARGINAL or r["margin"] < MARGINAL
                frozen = n in study[key]["grids"] and p in PLACEMENTS
                records.append(dict(section=key, grid=n, placement=p, stride=k, side=side, status=run["status"],
                                    edges=run["edges"],
                                    frozen=frozen, cells_per_chord=n*c/10.,
                                    n_error=None if r["n_at_reference"] is None else r["n_at_reference"]-N_CRITICAL,
                                    onset_shift=None if r["s_critical"] is None else (r["s_critical"]-ref[side]["s_n"])/c,
                                    slope=ref[side]["slope"]*c, stagnation_shift=(run["stagnation"]-exact_stag)/c,
                                    first=r["first"], flipped=r["first"] != "amplification", margin=r["margin"],
                                    marginal=marginal, lambda_above=r["lambda_above"],
                                    outside_table=r["outside_table"], probes=r["probes"]/c,
                                    n_curve=None if r["n"] is None else r["n"]-ref[side]["n"][:len(r["n"])]))
    return study, refs, records, judge(study, records)


def judge(study, records):
    """Record every check, and return the outcome of each frozen limit on the runs."""
    outcomes = []

    def limited(name, value, below):
        # Known only while the value is where the frozen run left it; otherwise an ordinary failure.
        known = name in KNOWN_UNMET and abs(value-KNOWN_UNMET[name]) <= KNOWN_DRIFT
        try:
            check(name, value, below=below, known_unmet=known)
        except AssertionError:
            pass      # reported with the others at the end
        outcomes.append(dict(name=name, value=value, met=abs(value) < below, below=below))

    def find(**keys):
        found = [r for r in records if all(r[k] == v for k, v in keys.items())]
        assert len(found) == 1, keys
        return found[0]
    for key, spec in study.items():
        for r in (r for r in records if r["section"] == key):
            tag = f"{spec['label']}, {r['grid']}², {r['placement']}, stride {r['stride']}, {r['side']}"
            if not r["frozen"]:
                tag += " (added after the frozen run)"
            check(f"{tag}: N error at the reference onset", r["n_error"] if r["n_error"] is not None else math.nan)
            if r["onset_shift"] is not None:
                check(f"{tag}: onset shift Δs/c", r["onset_shift"])
            check(f"{tag}: stagnation-point shift along the contour, /c", r["stagnation_shift"])
            check(f"{tag}: stations with λ > 0.1 before the onset", r["lambda_above"])
            check(f"{tag}: stations outside the shape table before the onset", r["outside_table"])
            check(f"{tag}: first event is amplification, as on the reference (1 yes, 0 no)", not r["flipped"])
        if "fine" not in spec or spec["fine"] not in spec["grids"]:
            continue
        for side in SIDES:
            for k in spec["strides"]:
                fine = {p: find(section=key, grid=spec["fine"], placement=p, stride=k, side=side) for p in PLACEMENTS}
                coarse = {p: find(section=key, grid=spec["coarse"], placement=p, stride=k, side=side)
                          for p in PLACEMENTS}
                tag = f"{spec['label']}, {side}, stride {k}"
                if any(r["marginal"] or r["n_error"] is None for r in (*fine.values(), *coarse.values())):
                    # Kept out of pass/fail, as frozen. The reference margins are 5 or more,
                    # so a marginal run, or one that stops before the reference onset, is
                    # itself a change: record it as a failure.
                    name = f"{tag}: limits skipped, a run is marginal or stops before the reference onset"
                    try:
                        check(name, math.nan, below=LIMIT_N)
                    except AssertionError:
                        pass
                    outcomes.append(dict(name=name, value=math.nan, met=False, below=None))
                    continue
                for p in PLACEMENTS:
                    limited(f"{tag}, {spec['fine']}² {p}: |N - N_crit| at the reference onset",
                            fine[p]["n_error"], below=LIMIT_N)
                change = max(abs(fine[p]["n_error"]-coarse[p]["n_error"]) for p in PLACEMENTS)
                limited(f"{tag}, {spec['fine']}²: N spread between placements, limit max(grid change, {SPREAD_FLOOR})",
                        abs(fine["centered"]["n_error"]-fine["shifted"]["n_error"]), below=max(change, SPREAD_FLOOR))
        # The error depends on placement more than on resolution, so the order is fitted
        # to the largest error over the placements run at each grid, with no limit.
        for side in SIDES:
            rows = [r for r in records if r["section"] == key and r["side"] == side and r["stride"] == 1
                    and r["n_error"] is not None]
            grids = sorted({r["grid"] for r in rows})
            worst = [max(abs(r["n_error"]) for r in rows if r["grid"] == n) for n in grids]
            for n, value in zip(grids, worst):
                count = sum(r["grid"] == n for r in rows)
                check(f"{spec['label']}, {side}, {n}²: largest |N - N_crit| at the reference onset over "
                      f"{count} placements", value)
            if len(grids) > 2:
                order(f"{spec['label']}, {side}: largest |N - N_crit| at the reference onset over placements",
                      grids, worst)
    return outcomes


def unexpected(outcomes, expected):
    """Describe how the unmet limits differ from the expected ones, or return None."""
    unmet = {o["name"]: o["value"] for o in outcomes if not o["met"]}
    moved = [name for name in set(unmet) & set(expected) if not abs(unmet[name]-expected[name]) <= KNOWN_DRIFT]
    if set(unmet) == set(expected) and not moved:
        return None
    return (f"Unmet limits changed. New: {sorted(set(unmet)-set(expected))}. "
            f"Now met or not evaluated: {sorted(set(expected)-set(unmet))}. Moved: {sorted(moved)}")


def write_csv(records, path):
    keys = ("section", "grid", "cells_per_chord", "placement", "stride", "side", "frozen", "status", "edges", "n_error", "onset_shift", "slope",
            "stagnation_shift", "first", "margin", "marginal", "lambda_above", "outside_table")
    with open(path, "w", encoding="utf-8", newline="\n") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(keys)
        for r in records:
            writer.writerow([f"{r[k]:.6g}" if isinstance(r[k], float) and math.isfinite(r[k]) else r[k]
                             for k in keys])


def plot(study, refs, records, path):
    """N error along the surface on the frozen coarse and fine grids, stride 1."""
    plt = plotting.pyplot()
    keys = list(study)
    fig, axes = plt.subplots(len(keys), 2, figsize=(12, 3.1*len(keys)), layout="constrained", squeeze=False)
    chords = {key: flow.chord for key, flow in flows().items()}
    for row, key in enumerate(keys):
        spec = study[key]
        grids = (spec["coarse"], spec["fine"]) if spec["fine"] in spec["grids"] else spec["grids"]
        for col, side in enumerate(SIDES):
            ax = axes[row, col]
            for n, color in zip(grids, (plotting.ORANGE, plotting.BLUE)):
                for p, style in zip(PLACEMENTS, ("-", "--")):
                    r = next(r for r in records if r["section"] == key and r["grid"] == n and r["placement"] == p
                             and r["stride"] == 1 and r["side"] == side)
                    if r["n_curve"] is not None:
                        ax.plot(r["probes"][:len(r["n_curve"])], r["n_curve"], style, color=color,
                                label=f"{n}², {p}")
            ax.axhspan(-LIMIT_N, LIMIT_N, color=plotting.GRID, zorder=0)
            ax.axvline(refs[key][side]["s_n"]/chords[key], color=plotting.INK, lw=.8, ls=":")
            ax.set(title=f"{spec['label']}, {side} side", ylabel="N − N exact", xlim=(0, None))
            ax.grid(alpha=.3)
            if row == len(keys)-1:
                ax.set_xlabel("s/c from stagnation")
        axes[row, 0].legend(frameon=False, fontsize=8, loc="lower left")
    fig.suptitle("N on cut-cell wall speeds minus N on exact wall speeds, stride 1. "
                 "Shaded: ±0.1, the limit at the exact onset (dotted).")
    plotting.save(fig, path)


def plot_resolution(study, records, path):
    """Largest N error at the exact onset over the placements run, against cells per chord."""
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout="constrained", sharey=True)
    for ax, side in zip(axes, SIDES):
        for key, color in zip(study, plotting.SERIES):
            rows = [r for r in records if r["section"] == key and r["side"] == side and r["stride"] == 1
                    and r["n_error"] is not None]
            grids = sorted({r["grid"] for r in rows})
            x = [next(r["cells_per_chord"] for r in rows if r["grid"] == n) for n in grids]
            worst = [max(abs(r["n_error"]) for r in rows if r["grid"] == n) for n in grids]
            ax.loglog(x, worst, "o-", color=color, label=study[key]["label"])
            for r in rows:
                ax.loglog(r["cells_per_chord"], abs(r["n_error"]), ".", color=color, alpha=.45, ms=5)
        ax.axhline(LIMIT_N, color=plotting.INK, lw=.8, ls=":")
        ax.set(title=f"{side.capitalize()} side", xlabel="Cells per chord")
        ax.grid(True, which="both", alpha=.3)
    axes[0].set_ylabel("|N − N_crit| at the exact onset")
    axes[0].legend(frameon=False, fontsize=8, loc="lower left")
    fig.suptitle("Line: largest over the placements at each grid. Dots: each placement. Dotted: the 0.1 limit.")
    plotting.save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("solve", type=Path)
    parser.add_argument("verify", type=Path)
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--extended", action="store_true", help="add the runs made after the frozen run")
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--plot-resolution", type=Path)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        study, refs, records, outcomes = campaign(args.solve.resolve(), args.verify.resolve(), Path(folder),
                                                  args.quick, args.extended)
    if args.csv:
        write_csv(records, args.csv)
    if args.plot:
        plot(study, refs, records, args.plot)
    if args.plot_resolution:
        plot_resolution(study, records, args.plot_resolution)
    for o in outcomes:
        if not o["met"]:
            print(f"Frozen limit not met: {o['name']}: {o['value']:.6g}")
    change = unexpected(outcomes, {} if args.quick else KNOWN_UNMET)
    if change:
        raise SystemExit(change)
