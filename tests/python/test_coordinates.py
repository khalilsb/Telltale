"""Coordinate files and NACA names become closed, well-ordered wall points."""
import json
import math
import sys

import numpy as np
import pytest

from aeroflow import cli, coordinates
from aeroflow.coordinates import CoordinateError, Section, load, naca4
from aeroflow.panel import Panels


def loop(per_side=40, gap=0., camber=.02):
    """Trailing edge, upper side, nose, lower side, trailing edge."""
    x = (1+np.cos(np.linspace(0, math.pi, per_side+1)))/2
    half = .17*np.sqrt(x)*(1-x)+gap/2*x
    middle = camber*4*x*(1-x)*x
    return np.vstack((np.column_stack((x, middle+half)), np.column_stack((x, middle-half))[-2::-1]))


def text(pts):
    return "".join(f"{x:.7f}  {y:.7f}\n" for x, y in pts)


def save(tmp_path, body, name="foil.dat"):
    path = tmp_path/name
    path.write_text(body, encoding="utf-8")
    return path


def test_every_layout_gives_the_same_section(tmp_path):
    pts = loop()
    n = len(pts)//2
    upper, lower = pts[n::-1], pts[n:]
    layouts = {
        "loop": "Title 1\n"+text(pts),
        "no-title": text(pts),
        "lower-first": "Title\n"+text(pts[::-1]),
        "tail-once": "Title\n"+text(pts[:-1]),
        "commas": "x,y\n"+text(pts).replace("  ", ","),
        "blocks-with-counts": f"Title\n {n+1}.  {n+1}.\n\n{text(upper)}\n{text(lower)}",
        "blocks": f"Title\n{text(upper)}\n{text(lower)}",
        "moved-and-scaled": "Title\n"+text(pts*2+(3, 0)),
    }
    found = {k: load(save(tmp_path, v, f"{k}.dat")).panels(200) for k, v in layouts.items()}
    for name, panels in found.items():
        assert np.abs(panels-found["loop"]).max() < 2e-6, name


def test_panels_satisfy_the_solver():
    for name in ("naca0012", "NACA 2412", "naca-4412"):
        pts = load(name).panels(256)
        assert len(pts) == 256
        assert tuple(pts[0]) == (1, 0) and tuple(pts[128]) == (0, 0)
        assert (pts[1:128, 1] > 0).all() and (pts[129:, 1] < 0).all()


@pytest.mark.parametrize("code, t", [("0012", .12), ("0009", .09), ("0021", .21)])
def test_naca_section_matches_its_formula(code, t):
    pts = naca4(code)
    assert pts[0] == pytest.approx((1, 0), abs=1e-15) and pts[-1] == pytest.approx((1, 0), abs=1e-15)
    assert 2*pts[:, 1].max() == pytest.approx(t, rel=2e-3)
    foil = Section(pts)
    assert foil.nose_radius == pytest.approx((5*t*.2969)**2/2, rel=2e-3)
    slope = 5*t*(.2969/2-.1260-2*.3516+3*.2843-4*.1036)
    assert foil.tail_angle == pytest.approx(2*math.degrees(math.atan(-slope)), abs=.01)


def test_nose_radius_is_stable_when_points_move(tmp_path):
    """Other points, rounding to six decimals: the radius changes by a few percent."""
    exact = (5*.12*.2969)**2/2
    for per_side in (50, 61, 80, 100):
        foil = load(save(tmp_path, text(np.round(naca4("0012", per_side), 6)), f"{per_side}.dat"))
        assert foil.nose_radius == pytest.approx(exact, rel=.05)


def test_open_trailing_edge_needs_consent(tmp_path):
    path = save(tmp_path, text(loop(gap=.0025, camber=0)))
    with pytest.raises(CoordinateError, match="open by 0.250% of chord. Use --close"):
        load(path)
    foil = load(path, close=True)
    assert foil.moved == pytest.approx(.00125, rel=1e-3)
    assert np.abs(foil.panels(200)-Section(loop(camber=0)).panels(200)).max() < 2e-5


@pytest.mark.parametrize("per_side", [30, 200])
@pytest.mark.parametrize("code", ["2412", "4415", "6412", "9412", "6406"])
def test_closing_a_cambered_section_leaves_no_hook(tmp_path, code, per_side):
    """Thickness laid across the mean line puts the upper end downstream of the lower one (#56)."""
    open_ends = naca4(code, per_side, closed=False)
    assert open_ends[0, 0] > 1 > open_ends[-1, 0]
    foil = load(save(tmp_path, text(open_ends)), close=True)
    built_in = load(f"naca{code}")
    assert foil.moved == pytest.approx(np.hypot(*(open_ends[0]-open_ends[-1]))/2, rel=2e-3)
    assert (foil.spline.p[1:-1, 0] < 0).all()       # every point of the file lies ahead of the tail
    pts = foil.panels(400)
    assert (pts[1:, 0] < 1).all()
    # Half a degree from the other way of closing, the rest from the file's rounding.
    assert foil.tail_angle == pytest.approx(built_in.tail_angle, abs=1)
    lift, expected = (2*Panels(p).solve(3.)[1] for p in (pts, built_in.panels(400)))
    assert lift == pytest.approx(expected, rel=5e-3)


def test_closing_moves_nothing_along_x_when_the_ends_face_each_other():
    """Ends at one x: only y changes, by half the gap at the tail and in proportion ahead of it."""
    pts = loop(gap=.0025)
    foil = Section(pts, close=True)
    np.testing.assert_array_equal(foil.spline.p[1:-1, 0], pts[1:-1, 0]-1)
    ramp = np.r_[-pts[1:41, 0], pts[41:-1, 0]]
    np.testing.assert_allclose(foil.spline.p[1:-1, 1], pts[1:-1, 1]+.00125*ramp, atol=1e-15)


@pytest.mark.parametrize("body, message", [
    ("Title\n1 0\n0 0\n", "found 2 points"),
    ("Title\n"+text(loop()[:20])+"abc def\n", "expected two numbers"),
    ("Title\n"+text(np.roll(loop()[:-1], 20, axis=0)), "must start at the trailing edge"),
    ("Title\n"+text(np.vstack((loop()[:9], loop()[8:]))), "repeated point"),
], ids=["short", "text", "start", "repeat"])
def test_unusable_files_say_why(tmp_path, body, message):
    with pytest.raises(CoordinateError, match=message):
        load(save(tmp_path, body))


def test_sides_that_cross_the_chord_line_give_the_nose_by_index(tmp_path):
    """With aft camber the lower side rises above the line through the tail: the nose is then the
    point farthest from the tail, and the case asks for the trailing-edge frame."""
    foil = load(save(tmp_path, "Title\n"+text(loop(camber=.12))))
    assert foil.by_index
    pts, nose = foil.wall(256)
    assert tuple(pts[0]) == (1, 0) and pts[nose, 0] == 0 and nose == 128
    assert pts[nose+1:, 1].max() > 0
    far = np.hypot(pts[:, 0]-1, pts[:, 1])
    assert far[nose] == pytest.approx(far.max(), abs=1e-4)
    case = coordinates.case(foil, "aft-camber", cells=160)
    assert case["geometry"]["nose_index"] == len(case["geometry"]["points"])//2
    assert case["geometry"]["frame"] == "trailing_edge_bisector"
    assert "frame" not in coordinates.case(load("naca2412"), "plain", cells=160)["geometry"]


@pytest.mark.parametrize("name", ["naca0000", "naca23012", "naca2012", "missing.dat"])
def test_unknown_names_are_refused(name):
    with pytest.raises(CoordinateError):
        load(name)


def test_command_writes_a_valid_case(tmp_path, monkeypatch, capsys):
    jsonschema = pytest.importorskip("jsonschema")
    out = tmp_path/"case.json"
    command = ["aero", "airfoil", "naca2412", "--alpha", "3", "--cells", "160", "--out", str(out)]
    monkeypatch.setattr(sys, "argv", command)
    cli.main()
    assert "nose radius" in capsys.readouterr().out
    case = json.loads(out.read_text(encoding="utf-8"))
    schema = json.loads((coordinates.ROOT/"schemas/case.schema.json").read_text(encoding="utf-8"))
    jsonschema.Draft202012Validator(schema).validate(case)
    assert case["freestream"]["angle_of_attack_deg"] == 3 and case["grid"]["cells"] == [160, 160]
    with pytest.raises(SystemExit, match="already exists"):
        cli.main()


def test_tail_panels_have_a_shortest_length():
    foil = load("naca0012")
    plain, even = foil.panels(512), foil.panels(512, tail=.004)
    def lengths(p): return np.hypot(*np.diff(np.r_[p, p[:1]], axis=0).T)
    side = foil.spline.s[-1]/2*foil.scale
    assert lengths(plain)[0] < .0001 and len(even) < len(plain)
    first = lengths(even)
    assert first[0] == pytest.approx(.004*side, rel=.05) and first[0] == pytest.approx(first[-1], rel=1e-6)
    assert first[:100].min() > .95*first[0]
    # The nose keeps its panels.
    np.testing.assert_allclose(lengths(plain)[246:266], lengths(even)[len(even)//2-10:len(even)//2+10], rtol=2e-2)
    for bad in (0., -.1, .5):
        with pytest.raises(CoordinateError, match="tail"):
            foil.panels(512, tail=bad)
