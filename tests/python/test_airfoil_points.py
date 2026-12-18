"""Airfoils given by points: accepted shapes run, badly ordered ones are refused."""
import cmath
import csv
import json
import math
from pathlib import Path
import subprocess

import numpy as np
import pytest

from aeroflow.airfoil import check_ownership, mapped, polygon, solve_frame
from test_golden import ROOT, executable


def points(per_side=64, chord=4.):
    """A symmetric section with a 24-degree trailing edge and its nose at x = -2."""
    x = [(1+math.cos(math.pi*k/per_side))/2 for k in range(per_side+1)]
    upper = [[chord*(t-.5), chord*.21*math.sqrt(t)*(1-t)] for t in x]
    upper[0][1] = upper[-1][1] = 0.
    return upper+[[x, -y] for x, y in upper[-2:0:-1]]


def run(tmp_path, pts, center=None, **domain):
    case = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
    del case["boundary_layer"]
    case["geometry"] = dict(kind="airfoil_points", center=center or [0, 0], points=pts, wall_tag="wall")
    case["grid"]["cells"] = [100, 100]
    case["domain"].update(dict(farfield="free_air"), **domain)
    config, out = tmp_path/"case.json", tmp_path/"out"
    config.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([executable(), "--case", config, "--out", out], capture_output=True, text=True)
    return proc, out


def test_points_run_and_leave_the_exact_pressure_blank(tmp_path):
    pts = points()
    proc, out = run(tmp_path, pts)
    assert proc.returncode == 0, proc.stderr
    diagnostics = json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))
    assert "analytic_circulation" not in diagnostics and "cp_rms" not in diagnostics
    assert 20 < diagnostics["trailing_edge_angle_deg"] < 26
    assert diagnostics["farfield_updates"] > 1
    rows = (out/"surface.csv").read_text(encoding="utf-8").splitlines()[1:]
    assert len(rows) == len(pts) and all(row.endswith(",") for row in rows)


def reverse(p): return p[:1]+p[:0:-1]
def open_edge(p): return [[p[0][0], .01]]+p[1:]
def repeated(p): return p[:5]+p[4:]
def no_nose(p): return [[x, y+.001 if k else 0.] for k, (x, y) in enumerate(p)]


@pytest.mark.parametrize("change, message", [
    (reverse, "airfoil points must run over the upper side"),
    (open_edge, "airfoil trailing edge must lie on y=0"),
    (repeated, "repeated airfoil point"),
    (no_nose, "airfoil points must run over the upper side"),
], ids=lambda v: getattr(v, "__name__", ""))
def test_bad_points_are_refused(tmp_path, change, message):
    proc, out = run(tmp_path, change(points()))
    assert proc.returncode == 2 and message in proc.stderr, proc.stderr
    assert not out.exists()


def turned(pts, degrees):
    """The section turned about its trailing edge, counterclockwise; the trailing edge stays on y = 0."""
    te, spin = complex(*pts[0]), complex(math.cos(math.radians(degrees)), math.sin(math.radians(degrees)))
    out = [[p.real, p.imag] for p in (te+(complex(*q)-te)*spin for q in pts)]
    out[0][1] = 0.
    return out


def frame_run(tmp_path, pts, alpha, center=(0, 0), **geometry):
    case = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
    del case["boundary_layer"]
    case["freestream"]["angle_of_attack_deg"] = alpha
    case["geometry"] = dict(kind="airfoil_points", center=list(center), points=pts, wall_tag="wall", **geometry)
    case["grid"]["cells"] = [100, 100]
    case["domain"]["farfield"] = "free_air"
    case["reference"]["moment_origin"] = pts[0]  # the trailing edge, which the turn leaves in place
    config, out = tmp_path/"case.json", tmp_path/"out"
    config.write_text(json.dumps(case), encoding="utf-8")
    return subprocess.run([executable(), "--case", config, "--out", out], capture_output=True, text=True), out


def test_a_turned_section_gives_the_loads_of_the_original(tmp_path):
    """Turned nose up by 15 degrees, more than half its 24-degree trailing edge, both walls leave the
    tail above y = 0. The bisector frame turns it back, so at 15 degrees less incidence the flow is the
    original's."""
    pts = points()
    nose = len(pts)//2
    (tmp_path/"a").mkdir(), (tmp_path/"b").mkdir()
    proc, plain = frame_run(tmp_path/"a", pts, 4.)
    assert proc.returncode == 0, proc.stderr
    up = turned(pts, -15.)
    assert up[-1][1] > 0 and up[1][1] > 0
    proc, out = frame_run(tmp_path/"b", up, -11., nose_index=nose, frame="trailing_edge_bisector")
    assert proc.returncode == 0, proc.stderr
    diagnostics = json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))
    assert diagnostics["frame_angle_deg"] == pytest.approx(15., abs=1e-9)
    loads = [json.loads((o/"result.json").read_text(encoding="utf-8"))["coefficients"] for o in (plain, out)]
    assert loads[1]["lift"] == pytest.approx(loads[0]["lift"], rel=1e-3)
    assert loads[1]["moment"] == pytest.approx(loads[0]["moment"], rel=1e-3)
    rows = [list(csv.DictReader((o/"surface.csv").open(encoding="utf-8"))) for o in (plain, out)]
    assert max(abs(float(a["cp"])-float(b["cp"])) for a, b in zip(*rows)) < 2e-3
    # Positions are those of the turned section, as given.
    mids = [((a[0]+b[0])/2, (a[1]+b[1])/2) for a, b in zip(up, up[1:]+up[:1])]
    assert max(abs(float(r["x"])-m[0])+abs(float(r["y"])-m[1]) for r, m in zip(rows[1], mids)) < 1e-12
    assert [r["side"] for r in rows[1]] == ["upper"]*nose+["lower"]*(len(pts)-nose)


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return [{k: float(v) for k, v in r.items() if k != "side" and v} for r in csv.DictReader(stream)]


def drooped(pts, slope=.15):
    """Camber that is zero at the nose and the tail and turns the tail down by `slope`."""
    return [[x, y+slope*(2-x)*(x+2)/4] for x, y in pts]


@pytest.mark.parametrize("shape, aligned", [("turned", False), ("turned", True), ("drooped", False)],
                         ids=["straight-wake", "wake-heights", "nose-off-the-line"])
def test_the_frame_carries_wall_and_wake_speeds(tmp_path, shape, aligned):
    """Wall and wake speeds are normal to their panel or wake interval, so they pass into the turned
    solve unchanged, and the wake leaves the edge along the bisector. The run must match the same
    section turned beforehand and solved in the chord frame, to the solver's tolerance, in every file
    the coupled loop reads, and the native wall pieces must lie in the cells the Python audit gives them.

    The turned section comes back with its nose on y = 0. The drooped one does not, so the grid
    gains a line through its nose, which the audit must rebuild too."""
    pts = turned(points(), -15.) if shape == "turned" else drooped(points())
    wake = dict(length_over_c=.5, method="prescribed_shape_decay", decay_length_over_c=.5,
                normal_speed=[2e-3*(1-k/8) for k in range(8)])
    if aligned:
        wake["y_over_c"] = [-.002*(k+1)**1.5 for k in range(8)]
    walls = [1e-3*math.sin(math.tau*(k+.5)/len(pts))**2 for k in range(len(pts))]

    def case_for(points_, alpha, **geometry):
        case = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
        case["freestream"]["angle_of_attack_deg"] = alpha
        case["reference"].update(length=4., area=4., moment_origin=[pts[0][0]+.03, -.01])  # the pivot
        case["geometry"] = dict(kind="airfoil_points", center=[.03, -.01], points=points_, wall_tag="wall",
                                nose_index=len(pts)//2, **geometry)
        case["grid"]["cells"] = [100, 100]
        case["domain"]["farfield"] = "free_air"
        case["wake"]["displacement"] = wake
        case["wall_normal_speed"] = walls
        return case

    framed = case_for(pts, -11. if shape == "turned" else -4., frame="trailing_edge_bisector")
    solve, lines = solve_frame(framed, polygon(framed))
    assert len(lines[1]) == 101+(shape == "drooped")+1  # the seam, and a line through the nose
    plain = case_for([[z.real, z.imag] for z in solve[:-1]], None)
    delta = math.degrees(cmath.phase((solve[1]-solve[0])/(complex(*pts[1])-solve[0])))
    plain["freestream"]["angle_of_attack_deg"] = framed["freestream"]["angle_of_attack_deg"]+delta
    outs = []
    for name, case in (("framed", framed), ("plain", plain)):
        (tmp_path/name).mkdir()
        config, out = tmp_path/name/"case.json", tmp_path/name/"out"
        config.write_text(json.dumps(case), encoding="utf-8")
        proc = subprocess.run([executable(), "--case", config, "--out", out], capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        outs.append(out)
    diag = json.loads((outs[0]/"diagnostics.json").read_text(encoding="utf-8"))
    assert diag["frame_angle_deg"] == pytest.approx(delta, abs=1e-12)
    assert diag["frame_pivot"] == pytest.approx([pts[0][0]+.03, -.01], abs=1e-15)
    check_ownership(framed, polygon(framed), outs[0], diag)
    loads = [json.loads((o/"result.json").read_text(encoding="utf-8"))["coefficients"] for o in outs]
    assert loads[0].keys() == loads[1].keys()
    for key in loads[1]:
        assert loads[0][key] == pytest.approx(loads[1][key], rel=1e-7, abs=1e-10), key
    files = ["prescribed_wall_flux.csv"]+(["wake_path.csv", "wake_deposits.csv"] if aligned else [])
    for name in files:
        a, b = (table(o/name) for o in outs)
        assert len(a) == len(b) > 0
        for x, y in zip(a, b):
            assert x == pytest.approx(y, rel=1e-7, abs=1e-10), name
    surface = [table(o/"surface.csv") for o in outs]
    for x, y in zip(*surface):
        for key in ("tangential_speed", "cp"):
            assert x[key] == pytest.approx(y[key], rel=1e-7, abs=1e-8)
    wakes = [json.loads((o/"viscous_wake.json").read_text(encoding="utf-8")) for o in outs]
    assert wakes[0]["drag_wake_momentum"] == pytest.approx(wakes[1]["drag_wake_momentum"], rel=1e-7)
    for x, y in zip(*(w["downstream"]["stations"] for w in wakes)):
        assert x["target_normal_speed"] == pytest.approx(y["target_normal_speed"], rel=1e-7, abs=1e-10)


def test_the_frame_exports_the_field_it_solved_on(tmp_path):
    """The field stays on the grid of the solve, so in the turned frame it is the field of the same
    section turned beforehand and solved in the chord frame. mesh.json gives the turn, which takes
    the body back to the points of the case."""
    pts = drooped(points())

    def case_for(points_, alpha, **geometry):
        case = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
        del case["boundary_layer"]
        case["freestream"]["angle_of_attack_deg"] = alpha
        case["geometry"] = dict(kind="airfoil_points", center=[.03, -.01], points=points_, wall_tag="wall",
                                nose_index=len(pts)//2, **geometry)
        case["grid"]["cells"] = [100, 100]
        case["domain"]["farfield"] = "free_air"
        return case

    framed = case_for(pts, -4., frame="trailing_edge_bisector")
    solve, _ = solve_frame(framed, polygon(framed))
    delta = math.degrees(cmath.phase((solve[1]-solve[0])/(complex(*pts[1])-solve[0])))
    plain = case_for([[z.real, z.imag] for z in solve[:-1]], -4.+delta)
    outs = []
    for name, case in (("framed", framed), ("plain", plain)):
        (tmp_path/name).mkdir()
        config, out = tmp_path/name/"case.json", tmp_path/name/"out"
        config.write_text(json.dumps(case), encoding="utf-8")
        proc = subprocess.run([executable(), "--case", config, "--out", out, "--field"], capture_output=True, text=True)
        assert proc.returncode == 0, proc.stderr
        outs.append(out)
    meshes = [json.loads((o/"mesh.json").read_text(encoding="utf-8")) for o in outs]
    assert meshes[0]["frame_angle_deg"] == pytest.approx(delta, abs=1e-12) and "frame_angle_deg" not in meshes[1]
    pivot = complex(*meshes[0]["frame_pivot"])
    assert pivot == pytest.approx(complex(pts[0][0]+.03, -.01), abs=1e-15)
    for key in ("x_faces", "y_faces", "cells", "body_vertices"):
        assert np.allclose(meshes[0][key], meshes[1][key], rtol=0, atol=1e-12), key
    back = [pivot+(complex(*p)-pivot)*cmath.exp(-1j*math.radians(meshes[0]["frame_angle_deg"]))
            for p in meshes[0]["body_vertices"]]
    assert max(abs(z-complex(x+.03, y-.01)) for z, (x, y) in zip(back, pts)) < 1e-12
    fields = [table(o/"field.csv") for o in outs]
    assert len(fields[0]) == len(fields[1]) == 100*102
    for a, b in zip(*fields):
        assert a.keys() == b.keys()
        for key in a:
            assert a[key] == pytest.approx(b[key], rel=1e-7, abs=1e-8), key


@pytest.mark.parametrize("dy", [1e-16, -1e-16])
def test_a_nose_a_hair_off_the_seam_on_a_grid_line(tmp_path, dy):
    """The nose sits on the vertical line x = -2. Turned and turned back, it can come out 1e-16 off
    y = 0, where that line only touches the wall: no solid, and the same flow as on the line."""
    pts = points()
    nose = len(pts)//2
    off = [list(p) for p in pts]
    off[nose][1] += dy
    (tmp_path/"a").mkdir(), (tmp_path/"b").mkdir()
    runs = [frame_run(tmp_path/d, p, 4., nose_index=nose) for d, p in (("a", pts), ("b", off))]
    assert all(proc.returncode == 0 for proc, _ in runs), runs[1][0].stderr
    lift = [json.loads((o/"result.json").read_text(encoding="utf-8"))["coefficients"]["lift"] for _, o in runs]
    assert lift[1] == pytest.approx(lift[0], rel=1e-9)


@pytest.mark.parametrize("turn, center", [(-15., (0, 0)), (-15., (.05, -.02)), (-11.7, (.07, .04))],
                         ids=["on-lines", "between-lines", "upper-dips-a-cell-ahead"])
def test_a_turned_section_needs_the_frame(tmp_path, turn, center):
    """Near the edge a wall crosses y = 0. Wherever the grid falls, that is refused, not solved wrong.

    Turned by 11.7 degrees, less than half the 24-degree edge, the upper side leaves the edge just above
    y = 0 and drops below it about a cell ahead."""
    proc, out = frame_run(tmp_path, turned(points(), turn), turn+4., center, nose_index=len(points())//2)
    assert proc.returncode == 2 and "trailing_edge_bisector turns the section" in proc.stderr, proc.stderr


@pytest.mark.parametrize("geometry, message", [
    (dict(nose_index=64, frame="trailing_edge_bisector", reverse=True), "must run counterclockwise"),
    (dict(frame="trailing_edge_bisector"), "needs points and nose_index"),
    (dict(nose_index=-3), "must not be negative"),
], ids=["clockwise", "no-nose", "negative"])
def test_the_frame_refuses_what_it_cannot_do(tmp_path, geometry, message):
    pts = points()
    if geometry.pop("reverse", False):
        pts = reverse(pts)
    proc, _ = frame_run(tmp_path, turned(pts, -15.), -11., **geometry)
    assert proc.returncode == 2 and message in proc.stderr, proc.stderr


def test_points_have_no_analytic_boundary(tmp_path):
    proc, _ = run(tmp_path, points(), farfield="analytic")
    assert proc.returncode == 2


def test_layers_on_points_match_the_mapped_airfoil(tmp_path):
    """The Joukowski airfoil gives the same loads from its map and from its points."""
    case = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
    case["domain"]["farfield"] = "free_air"
    shape = case["geometry"]
    n = shape["panels"]
    pts = [[p.real, p.imag] for p in (mapped(math.tau*k/n, shape) for k in range(n))]
    pts[0][1] = pts[n//2][1] = 0.
    loads = {}
    for name, geometry in (("map", shape), ("points", dict(kind="airfoil_points", center=shape["center"],
                                                            points=pts, wall_tag="wall"))):
        config, out = tmp_path/f"{name}.json", tmp_path/name
        config.write_text(json.dumps(dict(case, geometry=geometry)), encoding="utf-8")
        subprocess.run([executable(), "--case", config, "--out", out], check=True, capture_output=True)
        loads[name] = json.loads((out/"result.json").read_text(encoding="utf-8"))["coefficients"]
    assert loads["points"]["lift"] == pytest.approx(loads["map"]["lift"], rel=1e-3)
    assert loads["points"]["drag_wake_momentum"] == pytest.approx(loads["map"]["drag_wake_momentum"], rel=1e-4)


def test_origin_of_the_points_does_not_matter(tmp_path):
    """Coordinate files put the origin at the nose. The same layout must give the same lift."""
    circulation = []
    for shift in (0., 2., -2.):
        pts = [[x+shift, y] for x, y in points()]
        (tmp_path/str(shift)).mkdir()
        proc, out = run(tmp_path/str(shift), pts, center=[-shift, 0])
        assert proc.returncode == 0, proc.stderr
        circulation.append(json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))["circulation"])
    assert circulation[1:] == pytest.approx(circulation[:1]*2, rel=1e-6)


def surface(out):
    with (out/"surface.csv").open(newline="", encoding="utf-8") as stream:
        return np.array([float(r["tangential_speed"]) for r in csv.DictReader(stream)])


def blown(tmp_path, name, fit="focal_edges", alpha=0., speeds=None, pts=None, extra=None):
    """The section of this file on a centered grid, with blowing on its walls."""
    case = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
    del case["boundary_layer"]
    pts = pts or points()
    case["geometry"] = dict(kind="airfoil_points", center=[0, 0], points=pts, wall_tag="wall")
    case["grid"]["cells"] = [100, 100]
    case["domain"]["farfield"] = "free_air"
    case["freestream"]["angle_of_attack_deg"] = alpha
    case["solver"]["wall_velocity_fit"] = fit
    if extra:
        case["solver"]["extra_wall_velocity_fits"] = extra
    if speeds is not None:
        case["wall_normal_speed"] = list(speeds)
    config, out = tmp_path/f"{name}.json", tmp_path/name
    config.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([executable(), "--case", config, "--out", out], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    return json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))["circulation"], surface(out)


def test_equal_blowing_on_both_sides_keeps_the_symmetry(tmp_path):
    """The branch cut at the edge must not depend on which way a wall curves there."""
    concave = points()
    convex = [[x, (1 if k < 64 else -1)*.35*math.sqrt((2-x)/4)*math.sqrt((2+x)/4)*(2-x)**.5] for k, (x, _) in enumerate(concave)]
    convex[0][1] = convex[64][1] = 0.
    for name, pts in (("concave", concave), ("convex", convex)):
        n = len(pts)
        near = [max(0., 1-min(k, n-1-k)/16)*.05 for k in range(n)]
        gamma, speed = blown(tmp_path, name, speeds=near, pts=pts)
        assert abs(gamma) < 1e-6
        np.testing.assert_allclose(speed, -speed[::-1], atol=1e-6)


def test_blowing_on_the_upper_side_lowers_the_lift(tmp_path):
    n = len(points())
    plain, _ = blown(tmp_path, "plain", alpha=3.)
    upper, _ = blown(tmp_path, "upper", alpha=3., speeds=[.05 if k < 16 else 0. for k in range(n)])
    lower, _ = blown(tmp_path, "lower", alpha=3., speeds=[.05 if k >= n-16 else 0. for k in range(n)])
    assert upper < plain < lower
    # The flow is linear in the sources, and the section is symmetric.
    assert upper+lower == pytest.approx(2*plain, rel=1e-5)


def test_edge_fit_changes_the_speed_only_near_the_tail(tmp_path):
    gamma, old = blown(tmp_path, "nose", fit="focal_nose", alpha=3.)
    same, new = blown(tmp_path, "edges", alpha=3.)
    assert same == gamma
    x = np.array([p[0] for p in points()])
    far = (x < 2-6.5*.1) & (np.roll(x, -1) < 2-6.5*.1)
    np.testing.assert_array_equal(old[far], new[far])
    # The flow stops at an edge of finite angle. Only the new fit follows it down.
    assert abs(new[0]) < abs(old[0])


@pytest.mark.parametrize("blowing", [False, True])
def test_one_solve_gives_the_speeds_of_several_fits(tmp_path, blowing):
    """The fit only reads the speed from the solved potential: each extra column is,
    bit for bit, what a solve with that fit gives."""
    n = len(points())
    speeds = [.05*math.exp(-min(k, n-k)/8) for k in range(n)] if blowing else None
    gamma, nose = blown(tmp_path, "both", fit="focal_nose", alpha=3., speeds=speeds, extra=["focal_edges", "tapered"])
    with (tmp_path/"both"/"surface.csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    for fit in ("focal_edges", "tapered"):
        alone, speed = blown(tmp_path, fit, fit=fit, alpha=3., speeds=speeds)
        assert alone == gamma
        np.testing.assert_array_equal([float(r[f"tangential_speed_{fit}"]) for r in rows], speed)
    np.testing.assert_array_equal(blown(tmp_path, "nose", fit="focal_nose", alpha=3., speeds=speeds)[1], nose)
    diagnostics = json.loads((tmp_path/"both"/"diagnostics.json").read_text(encoding="utf-8"))
    assert diagnostics["extra_wall_velocity_fits"] == ["focal_edges", "tapered"]


def test_edge_fit_needs_points(tmp_path):
    case = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
    case["solver"]["wall_velocity_fit"] = "focal_edges"
    config = tmp_path/"case.json"
    config.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([executable(), "--case", config, "--out", tmp_path/"out"], capture_output=True, text=True)
    assert proc.returncode == 2 and "focal_edges needs an airfoil given by points" in proc.stderr
    del case["solver"]["wall_velocity_fit"]
    case["solver"]["extra_wall_velocity_fits"] = ["focal_edges"]
    config.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([executable(), "--case", config, "--out", tmp_path/"extra"], capture_output=True, text=True)
    assert proc.returncode == 2 and "focal_edges needs an airfoil given by points" in proc.stderr
