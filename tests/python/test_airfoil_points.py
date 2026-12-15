"""Airfoils given by points: accepted shapes run, badly ordered ones are refused."""
import json
import math
from pathlib import Path
import subprocess

import pytest

from aeroflow.airfoil import mapped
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
