"""The independent finite-wing references in aeroflow.wing, and the wing case schema."""
import json
import math
import os
from pathlib import Path
import subprocess

import jsonschema
import numpy as np
import pytest

from aeroflow import thick_panel, wing
from aeroflow.coordinates import naca4
from aeroflow.panel import Panels

ROOT = Path(__file__).resolve().parents[2]


def elliptic_chord(aspect, span=2.):
    root = 4*span/(math.pi*aspect)
    return lambda y: root*np.sqrt(np.clip(1-(2*y/span)**2, 0, None))


@pytest.mark.parametrize("aspect", [4, 8, 20])
def test_lifting_line_of_an_elliptic_wing_is_prandtls(aspect):
    alpha = math.radians(3)
    cl, cdi, e, ar, _ = wing.glauert(elliptic_chord(aspect), 2., alpha)
    assert ar == pytest.approx(aspect, rel=1e-6)
    assert cl == pytest.approx(2*math.pi*aspect/(aspect+2)*alpha, rel=1e-6)
    assert e == pytest.approx(1, abs=1e-9)
    assert cdi == pytest.approx(cl**2/(math.pi*aspect), rel=1e-6)


def test_lifting_line_of_a_rectangular_wing_is_less_efficient():
    cl, _, e, _, circulation = wing.glauert(lambda y: np.ones_like(y)*.25, 2., math.radians(3))
    assert .9 < e < 1
    y = np.array([0, .5, .9])
    assert np.all(np.diff(circulation(y)) < 0)


def test_trefftz_plane_of_an_elliptic_load_at_cosine_midpoints():
    n = 64
    edges = -np.cos(np.pi*np.arange(n+1)/n)
    mid = -np.cos(np.pi*(np.arange(n)+.5)/n)
    trace = np.stack([np.zeros(n+1), edges, np.zeros(n+1)], axis=1)
    load = np.sqrt(1-mid**2)
    f = wing.trefftz(trace, load, np.array([1., 0, 0]), (mid-edges[:-1])/np.diff(edges))
    e = 2*f["lift"]**2/(math.pi*4*f["drag"])
    assert e == pytest.approx(1, abs=1e-12)
    assert f["side"] == pytest.approx(0, abs=1e-14)


def test_thick_panels_mirror_and_turn_with_the_incidence():
    y, edge, up = thick_panel.rectangular_wing(4, .12, 3., 8, 4)
    _, _, down = thick_panel.rectangular_wing(4, .12, -3., 8, 4)
    _, _, whole = thick_panel.rectangular_wing(4, .12, 3., 8, 4, whole=True)
    assert np.allclose(whole, np.r_[up[::-1], up], atol=1e-11) and np.allclose(up, -down, atol=1e-11)
    thin = wing.solve({"sections": [{"y": 0, "chord": 1}, {"y": 2, "chord": 1}], "lattice": {"chordwise": 4, "spanwise": 16}}, 3.)[2]
    assert 1.0 < thick_panel.lift_coefficient(edge, up)/thin["lift"] < 1.12


def test_the_wake_of_the_thick_panels_can_leave_the_stream():
    plain, along, flat = (thick_panel.rectangular_wing(4, .12, 4., 8, 4, **o)[2] for o in ({}, {"wake_angle": 4.}, {"wake_angle": 0.}))
    assert np.array_equal(plain, along)
    assert 1e-5 < np.abs(flat/plain-1).max() < 5e-3


def test_tapered_thick_panels():
    # A wing that is rectangular but for rounding takes the general path and must give the same wing.
    _, edge, plain = thick_panel.rectangular_wing(4, .12, 3., 8, 4)
    _, _, general = thick_panel.tapered_wing(4, 1., (.12, .12+1e-13), 3., 8, 4)
    assert np.abs(general-plain).max() < 1e-8                     # its points lie 1e-7 panels inside the surface
    # Its halves are mirrored or both panelled, and it turns with the incidence.
    y, edge, up = thick_panel.tapered_wing(6, .5, (.18, .12), 4., 10, 5)
    _, _, down = thick_panel.tapered_wing(6, .5, (.18, .12), -4., 10, 5)
    _, _, whole = thick_panel.tapered_wing(6, .5, (.18, .12), 4., 10, 5, whole=True)
    assert np.abs(whole-np.r_[up[::-1], up]).max() < 1e-9
    assert np.abs(up+down).max() < 1e-9
    assert edge[-1] == 2.25
    thin = wing.solve({"sections": [{"y": 0, "chord": 1}, {"y": 2.25, "x_leading": .125, "chord": .5}]}, 4.)[2]
    assert 1.0 < thick_panel.lift_coefficient(edge, up, .5)/thin["lift"] < 1.2
    with pytest.raises(ValueError, match="taper"):
        thick_panel.tapered_wing(6, 0., (.18, .12), 4., 10, 5)


def test_swept_twisted_thick_panels():
    # Without angles it is the rectangular wing. The points lie 1e-7 panels inside the surface.
    _, _, plain = thick_panel.rectangular_wing(4, .12, 3., 8, 4)
    assert np.abs(thick_panel.lofted_wing(4, .12, 3., 8, 4)[2]/plain-1).max() < 1e-6
    # Upside down it carries the opposite load.
    angles = {"sweep": 20., "twist": -4., "dihedral": 5.}
    y, edge, up = thick_panel.lofted_wing(4, .12, 4., 8, 4, **angles)
    down = thick_panel.lofted_wing(4, .12, -4., 8, 4, sweep=20., twist=4., dihedral=-5.)[2]
    assert np.abs(up+down).max() < 1e-9
    # Sweep moves load outboard and washout moves it inboard; a turned section keeps its thickness and loses a hair of chord.
    swept, twisted = (thick_panel.lofted_wing(4, .12, 3., 8, 4, **{k: angles[k]})[2] for k in ("sweep", "twist"))
    assert swept[0]/plain[0] < swept[2]/plain[2] and twisted[0]/plain[0] > twisted[2]/plain[2]
    lead, chord, across = thick_panel.lofted_section(np.array([0., 1., 2.]), 2., **angles)
    assert np.allclose(np.linalg.norm(chord, axis=1), [1, math.cos(math.radians(2)), 1]) and np.allclose((chord*across).sum(axis=1), 0)
    assert np.allclose(lead[2]+.25*chord[2], [.25+2*math.tan(math.radians(20)), 2*math.tan(math.radians(5))])
    assert chord[2, 1] > 0                                        # nose down: the tail is the higher end
    with pytest.raises(ValueError, match="60"):
        thick_panel.lofted_wing(4, .12, 4., 8, 4, sweep=70)


def test_thick_panels_with_dihedral():
    # In the middle of a long wing only the stream square to its plane lifts, U sin(4) cos(30), on a section thinner by cos(30).
    y, _, flat = thick_panel.lofted_wing(200, .12, 4., 12, 12)
    climbing = thick_panel.lofted_wing(200, .12, 4., 12, 12, dihedral=30.)[2]
    thinner = thick_panel.lofted_wing(200, .12*math.cos(math.radians(30)), 4., 12, 12)[2]
    k = np.argmin(np.abs(y-45))
    assert climbing[k]/thinner[k] == pytest.approx(math.cos(math.radians(30)), rel=.02) and climbing[k] < flat[k]
    # `root` narrows the strips at both ends and keeps the span.
    y, edge, load = thick_panel.lofted_wing(6, .12, 4., 8, 8, root=True)
    assert edge[0] == 0 and edge[-1] == pytest.approx(3) and np.allclose(np.diff(edge), np.diff(edge)[::-1]) and np.diff(edge)[0] < np.diff(edge)[4]
    assert thick_panel.lift_coefficient(edge, load) == pytest.approx(thick_panel.lift_coefficient(*thick_panel.lofted_wing(6, .12, 4., 8, 8)[1:]), rel=.01)


def test_thick_panels_refuse_an_open_body():
    corners = np.array([[[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]], float)
    centre, normal = thick_panel.panels(corners)
    with pytest.raises(ValueError, match="close"):
        thick_panel.influence(centre, corners, normal, False)


def test_elliptic_builder():
    case = wing.elliptic(8, 40, 2)
    s = case["sections"]
    assert s[0]["y"] == 0 and s[-1]["chord"] == 0 and len(s) == 21
    assert all(abs(d["x_leading"]+d["chord"]/4) < 1e-15 for d in s)   # straight quarter-chord line
    lat = wing.lattice(case)
    assert lat.span == 2 and lat.area == pytest.approx(math.pi*2*(4*2/(math.pi*8))/4, rel=2e-3)


def test_wing_example_matches_the_schema():
    schema = json.loads((ROOT/"schemas/wing.schema.json").read_text(encoding="utf-8"))
    validator = jsonschema.Draft202012Validator(schema)
    case = json.loads((ROOT/"examples/wing.json").read_text(encoding="utf-8"))
    validator.validate(case)
    for bad in ({"lattice": {"spanwise": 41}}, {"sections": case["sections"][:1]}, {"unknown": 1}):
        assert not validator.is_valid({**case, **bad})
    case = json.loads((ROOT/"examples/wing-profile-drag.json").read_text(encoding="utf-8"))
    validator.validate(case)
    layer = case["boundary_layer"]
    for bad in ({"reynolds": 0}, {"section_panels": 401}, {"trip_x_over_c": 1}, {"unknown": 1},
                {"transition": {"at_laminar_separation": "ignore"}}):
        assert not validator.is_valid({**case, "boundary_layer": {**layer, **bad}})
    assert not validator.is_valid({**case, "boundary_layer": {"reynolds": 1e6}})
    coupled = {**layer, "coupling": "displacement"}
    validator.validate({**case, "boundary_layer": coupled})
    for bad in ({"drag_station_x_over_c": .98}, {"turbulent_model": "head"}, {"coupling": "two_way"}):
        assert not validator.is_valid({**case, "boundary_layer": {**coupled, **bad}})
    for name in ("wing-coupled", "wing-thickness", "wing-mach", "wing-varying"):
        validator.validate(json.loads((ROOT/f"examples/{name}.json").read_text(encoding="utf-8")))
    thick = {k: v for k, v in case.items() if k != "boundary_layer"} | {"thickness": .12}
    validator.validate(thick)
    for bad in ({"thickness": 0}, {"thickness": .5}, {"beta": 2}, {"circulation": [.1]}):
        assert not validator.is_valid({**thick, **bad})
    fast = {**thick, "mach": .5}
    validator.validate(fast)
    for bad in ({"mach": 1}, {"mach": -.1}, {"beta": 2}, {"circulation": [.1]}, {"boundary_layer": layer}):
        assert not validator.is_valid({**fast, **bad})
    validator.validate({**case, "mach": 0})                  # Mach 0 is no Mach number
    partly = {"sections": [{"y": 0, "chord": 1, "thickness": .18}, {"y": 2, "chord": 1}], "alpha": 2}
    assert not validator.is_valid(partly)                    # the other section has no thickness from anywhere
    validator.validate({**partly, "thickness": .12})
    own = {**case, "sections": [{**s, "thickness": .15, "camber": {"maximum": .01}} for s in case["sections"]],
           "boundary_layer": {k: v for k, v in layer.items() if k != "section_thickness"}}
    validator.validate(own)
    for bad in ({"boundary_layer": layer}, {"beta": 2}, {"circulation": [.1]},
                {"sections": [{**s, "thickness": 0} for s in own["sections"]]},
                {"sections": [{**s, "camber": {"position": .4}} for s in own["sections"]]}):
        assert not validator.is_valid({**own, **bad})


def test_slipstream_example_matches_the_schema():
    validator = jsonschema.Draft202012Validator(json.loads((ROOT/"schemas/wing.schema.json").read_text(encoding="utf-8")))
    case = json.loads((ROOT/"examples/wing-slipstream.json").read_text(encoding="utf-8"))
    validator.validate(case)
    tube = case["slipstreams"][0]
    for bad in ({"radius": 0}, {"speed": 0}, {"ahead": 0}, {"behind": 0}, {"y": -1}, {"unknown": 1},
                {"panels": {"around": 26}}, {"panels": {"along": 31}}):
        assert not validator.is_valid({**case, "slipstreams": [{**tube, **bad}]})
    assert not validator.is_valid({**case, "slipstreams": [{k: v for k, v in tube.items() if k != "behind"}]})
    assert not validator.is_valid({**case, "slipstreams": []})
    for bad in ({"mach": .3}, {"thickness": .12}, {"beta": 2}, {"circulation": [.1]}, {"panels": True},
                {"boundary_layer": {"section_thickness": .12, "reynolds": 1e6}},
                {"lattice": {"spacing": "sections"}},
                {"sections": [{**s, "thickness": .12} for s in case["sections"]]}):
        assert not validator.is_valid({**case, **bad})
    validator.validate({**case, "mach": 0, "beta": 0, "panels": False})


def test_wing_guide_lists_every_schema_field():
    schema = json.loads((ROOT/"schemas/wing.schema.json").read_text(encoding="utf-8"))
    guide = (ROOT/"docs/guide/wing.md").read_text(encoding="utf-8")
    names = set(schema["properties"])
    layer = schema["properties"]["boundary_layer"]
    tube = schema["properties"]["slipstreams"]["items"]
    for block in [*(schema["properties"][n] for n in ("sections", "camber", "lattice")), layer,
                  layer["properties"]["transition"], tube, tube["properties"]["panels"]]:
        names |= set((block.get("items", block))["properties"])
    missing = sorted(n for n in names if f"`{n}`" not in guide)
    assert not missing, missing


def aero_wing():
    # AERO_SOLVE selects the build; aero-wing sits beside it.
    solve = Path(os.environ.get("AERO_SOLVE", ROOT/"build/msvc/Release/aero-solve.exe"))
    path = solve.with_name(solve.name.replace("aero-solve", "aero-wing"))
    if not path.exists():
        pytest.skip(f"aero-wing not built at {path}")
    return path.resolve()


def test_slipstreams_refuse_what_no_check_covers(tmp_path):
    exe = aero_wing()
    case = json.loads((ROOT/"examples/wing-slipstream.json").read_text(encoding="utf-8")) | {"alpha": 2}
    tube = case["slipstreams"][0]
    path = tmp_path/"wing.json"

    def run(c):
        path.write_text(json.dumps(c), encoding="utf-8")
        return subprocess.run([exe, "--case", path, "--out", "-"], capture_output=True, text=True)
    good = run(case)
    assert good.returncode == 0, good.stderr
    point = json.loads(good.stdout)["points"][0]
    assert point["far_field"]["drag"] is None and point["moment"] is None and point["near_field"]["lift"] > 0
    assert {s["speed"] for s in point["strips"]} == {1., tube["speed"]}
    zero = run({**case, "mach": 0, "beta": 0, "panels": False})
    assert zero.returncode == 0, zero.stderr
    assert json.loads(zero.stdout)["points"][0]["near_field"]["lift"] == point["near_field"]["lift"]
    for bad in ({"mach": .3}, {"thickness": .12}, {"beta": 2}, {"circulation": [.1]}, {"panels": True},
                {"boundary_layer": {"section_thickness": .12, "reynolds": 1e6}}, {"lattice": {"spacing": "sections"}},
                {"slipstreams": [{**tube, "y": 2.4}]}, {"slipstreams": [{**tube, "unknown": 1}]},
                {"slipstreams": [{**tube, "panels": {"around": 26}}]}, {"slipstreams": []},
                {"slipstreams": [{**tube, "panels": {"around": 8192, "along": 8192}}]},
                {"sections": [{"y": 0, "chord": 1}, {"y": 2.625, "chord": 1, "z": .2}]}):
        result = run({**case, **bad})
        assert result.returncode == 1 and "aero-wing:" in result.stderr, bad


def run_lattice(lattice, folder):
    path = folder/"wing.json"
    path.write_text(json.dumps({"sections": [{"y": 0, "chord": 1}, {"y": 1, "chord": 1}], "alpha": 4,
                                "lattice": lattice}), encoding="utf-8")
    return subprocess.run([aero_wing(), "--case", path, "--out", "-"], capture_output=True, text=True)


@pytest.mark.parametrize("lattice", [
    {"spanwise": 2**32+8}, {"chordwise": 2**32+1}, {"chordwise": 2**63+1},   # these once wrapped to 8, 1 and 1
    {"chordwise": 2.5}, {"chordwise": "4"}, {"chordwise": 0}, {"spanwise": 41}, {"chordwise": 8, "spanwise": 2048}])
def test_aero_wing_rejects_bad_panel_counts(lattice, tmp_path):
    proc = run_lattice(lattice, tmp_path)
    assert proc.returncode != 0
    assert "panels" in proc.stderr or "whole number" in proc.stderr, proc.stderr


def test_aero_wing_takes_whole_numbers_written_as_floats(tmp_path):
    proc = run_lattice({"chordwise": 2.0, "spanwise": 10.0}, tmp_path)
    assert proc.returncode == 0, proc.stderr
    geometry = json.loads(proc.stdout)["geometry"]
    assert (geometry["chordwise"], geometry["spanwise"]) == (2, 10)


LAYER = {"section_thickness": .12, "reynolds": 3e6, "trip_x_over_c": .05}
PLAIN = {"sections": [{"y": 0, "chord": 1}, {"y": 2, "chord": 1}], "lattice": {"chordwise": 2, "spanwise": 8}}


def strips(case, layer=LAYER, alpha=2.):
    point = wing.run(aero_wing(), dict(case, alpha=alpha, boundary_layer=layer))["points"][0]
    return point, point["boundary_layer"]


def test_strips_add_up_to_the_wing():
    point, layer = strips(PLAIN)
    assert len(layer["strips"]) == 8
    assert sum(s["area_fraction"] for s in layer["strips"]) == pytest.approx(1, abs=1e-12)
    assert layer["profile_drag"] == pytest.approx(
        sum(s["profile_drag"]*s["area_fraction"] for s in layer["strips"]), rel=1e-12)
    assert layer["total_drag"] == pytest.approx(layer["profile_drag"]+point["far_field"]["drag"], rel=1e-12)
    assert layer["marched"] == {"profile_drag": layer["profile_drag"], "area_fraction": 1}
    left, right = layer["strips"][:4], layer["strips"][:3:-1]
    for a, b in zip(left, right):
        assert a["profile_drag"] == pytest.approx(b["profile_drag"], rel=1e-9)
        assert a["flags"] == b["flags"]


def test_layers_leave_the_inviscid_loads_alone():
    point, _ = strips(PLAIN)
    bare = wing.run(aero_wing(), dict(PLAIN, alpha=2.))["points"][0]
    del point["boundary_layer"]
    assert point == bare


def test_flags_mark_tip_root_kink_and_sweep():
    unswept = strips(PLAIN, alpha=0.)[1]["strips"]
    assert [s["flags"] for s in unswept] == [["tip"]]+[[]]*6+[["tip"]]   # the end strips, however wide
    cranked = {"sections": [{"y": 0, "chord": 1}, {"y": 2, "chord": 1, "x_leading": 2}, {"y": 4, "chord": 1, "x_leading": 2}],
               "lattice": {"chordwise": 2, "spanwise": 24}}
    layer = strips(cranked, alpha=0.)[1]
    by_y = {round(s["y"], 3): set(s["flags"]) for s in layer["strips"] if s["y"] > 0}
    ys = sorted(by_y)
    assert "root" in by_y[ys[0]] and "sweep" in by_y[ys[0]]
    assert "tip" in by_y[ys[-1]] and "sweep" not in by_y[ys[-1]]
    assert all(("kink" in by_y[y]) for y in ys if abs(y-2) < .4)
    assert not any("kink" in by_y[y] for y in ys if abs(y-2) > .9)
    flagged = sum(s["area_fraction"] for s in layer["strips"] if set(s["flags"]) & {"tip", "root", "kink", "sweep", "spanwise_flow"})
    total = sum(s["area_fraction"] for s in layer["strips"])
    assert layer["doubtful_area_fraction"] == pytest.approx(flagged/total, rel=1e-12)


@pytest.mark.parametrize("spanwise", [24, 26, 40, 42, 80])
@pytest.mark.parametrize("turn,expected", [(4., False), (6., True), (9.5, True)])
def test_a_kink_is_found_wherever_the_strip_edges_fall(spanwise, turn, expected):
    case = {"sections": [{"y": 0, "chord": 1}, {"y": 1.5, "chord": 1},
                         {"y": 3, "chord": 1, "x_leading": 1.5*math.tan(math.radians(turn))}],
            "lattice": {"chordwise": 1, "spanwise": spanwise}}
    flagged = [s["y"] for s in strips(case, alpha=0.)[1]["strips"] if "kink" in s["flags"]]
    assert bool(flagged) == expected
    assert all(abs(abs(y)-1.5) < .6 for y in flagged)


def test_trip_ahead_of_stagnation_keeps_both_sides():
    case = {"sections": [{"y": k, "chord": 1} for k in range(3)], "lattice": {"chordwise": 1, "spacing": "sections"},
            "circulation": [.85, -.85, .85, .85]}
    s = strips(case, dict(LAYER, trip_x_over_c=.005), alpha=0.)[1]["strips"]
    down, up = s[1], s[2]
    # Lift down: the upper side stagnates behind the trip, and the lower side is still marched.
    assert down["failure"]["side"] == "upper" and "ahead of this side's stagnation point" in down["failure"]["reason"]
    assert down["lower"]["transition_cause"] is not None
    # Lift up: the upper side separates first, and the lower side's trip does not hide it.
    assert up["failure"]["side"] == "upper" and 0 < up["failure"]["x_over_c"] < 1


def test_pointed_tip_names_the_low_reynolds_number():
    case = {"sections": [{"y": 0, "chord": 1.5}, {"y": 3, "chord": 0}], "lattice": {"chordwise": 2, "spanwise": 40}}
    layer = strips(case)[1]
    failed = [s for s in layer["strips"] if s["failure"]]
    assert failed and all("low_reynolds" in s["flags"] and s["reynolds"] < 1e5 for s in failed)
    assert layer["profile_drag"] is None and layer["marched"]["area_fraction"] > .999


def test_spanwise_flow_is_half_the_shed_vorticity():
    case = {"sections": [{"y": k, "chord": 1} for k in range(3)], "lattice": {"chordwise": 1, "spacing": "sections"},
            "circulation": [.1, .3, .3, .1]}
    s = strips(case, alpha=0.)[1]["strips"]
    assert s[1]["spanwise_speed"] == pytest.approx(.1)        # (0.3 - 0.1) over one chord, halved
    assert s[0]["spanwise_speed"] == pytest.approx(.1)        # 0.1 over the half strip to the tip gives the same
    assert s[1]["lift_coefficient"] == pytest.approx(.6)


def test_failed_strip_withholds_the_total():
    policy = {k: v for k, v in LAYER.items() if k != "trip_x_over_c"}
    policy.update(reynolds=3e5, transition={"at_laminar_separation": "fail"})
    _, layer = strips(PLAIN, policy)
    assert layer["profile_drag"] is None and layer["total_drag"] is None
    failed = [s for s in layer["strips"] if s["failure"]]
    assert failed and all(s["profile_drag"] is None for s in failed)
    assert all(s["failure"]["side"] in ("upper", "lower") and 0 < s["failure"]["x_over_c"] < 1
               and "laminar separation" in s["failure"]["reason"] for s in failed)


COUPLED = dict(LAYER, reynolds=6e6, transition_length_over_c=.01, coupling="displacement")


def test_coupled_strips_lower_the_lift_and_keep_the_one_way_wing_beside_it():
    point, layer = strips(PLAIN, COUPLED)
    bare = wing.run(aero_wing(), dict(PLAIN, alpha=2.))["points"][0]
    coupling = layer["coupling"]
    assert coupling["converged"] and coupling["coupled_area_fraction"] == pytest.approx(1, abs=1e-12)
    assert coupling["one_way"] == {k: bare[k] for k in ("near_field", "far_field", "moment", "root_bending")}
    assert .9 < point["far_field"]["lift"]/bare["far_field"]["lift"] < .98
    assert point["root_bending"] < bare["root_bending"]
    assert layer["total_drag"] == pytest.approx(layer["profile_drag"]+point["far_field"]["drag"], rel=1e-12)
    for s, coupled, plain in zip(layer["strips"], point["strips"], bare["strips"]):
        assert s["incidence_lowered"] > 0
        assert s["one_way_circulation"] == pytest.approx(plain["circulation"], rel=1e-12)
        assert s["lift_coefficient"] == pytest.approx(2*coupled["circulation"]/coupled["chord"], rel=1e-12)
        # Each pass settles for at least three passes of the section, and a thin section needs no gentle start.
        assert s["updates"] >= 3*coupling["passes"] and s["gentle_start"] is False
    # A symmetric wing upside down carries the same load the other way.
    down, under = strips(PLAIN, COUPLED, alpha=-2.)
    assert down["far_field"]["lift"] == pytest.approx(-point["far_field"]["lift"], rel=1e-4)
    assert under["profile_drag"] == pytest.approx(layer["profile_drag"], rel=1e-4)


def test_a_strip_that_cannot_be_coupled_takes_its_neighbours_incidence():
    # The last strips are too small for the turbulent model behind the trip.
    case = {"sections": [{"y": 0, "chord": 1}, {"y": 2, "chord": .002}], "lattice": {"chordwise": 2, "spanwise": 12}}
    _, layer = strips(case, COUPLED, alpha=2.)
    ends = layer["strips"][0], layer["strips"][-1]
    assert [s for s in layer["strips"] if s["failure"]] == list(ends)
    for s, inboard in zip(ends, (layer["strips"][1], layer["strips"][-2])):
        assert s["failure"]["reason"] and s["profile_drag"] is None
        assert s["incidence_lowered"] == pytest.approx(inboard["incidence_lowered"], rel=1e-3)
    coupling = layer["coupling"]
    assert not coupling["converged"] and .9 < coupling["coupled_area_fraction"] < 1
    assert layer["profile_drag"] is None and layer["marched"]["profile_drag"] > 0


THICK = dict(PLAIN, thickness=.12)
LOADS = ("near_field", "far_field", "moment", "root_bending")


def solved(case, alpha=2.):
    return wing.run(aero_wing(), dict(case, alpha=alpha))["points"][0]


def test_thickness_raises_the_lift_and_keeps_the_thin_wing_beside_it():
    point, bare = solved(THICK), solved(PLAIN)
    thick = point["thickness"]
    assert thick["converged"] and thick["passes"] <= 6
    assert thick["thin"] == {k: bare[k] for k in LOADS}
    assert 1.04 < point["far_field"]["lift"]/bare["far_field"]["lift"] < 1.1
    assert all(d < 0 for d in thick["incidence_lowered"]) and len(thick["incidence_lowered"]) == 8
    assert thick["zero_lift_alpha"]["lattice"] == pytest.approx(0, abs=1e-12)
    # The forces are taken in the true stream, not in the one that meets the strips.
    near = [p["near_field"]["lift"]/p["far_field"]["lift"] for p in (point, bare)]
    assert near[0] == pytest.approx(near[1], abs=1e-3)
    drag = [p["near_field"]["drag"]/p["far_field"]["drag"] for p in (point, bare)]
    assert drag[0] == pytest.approx(drag[1], abs=.02)
    assert "thickness" not in bare


def test_the_incidence_thickness_adds_is_the_difference_of_the_two_sections():
    point = solved(dict(THICK, camber={"maximum": .02}, thickness=.15), alpha=3.)
    section = Panels(naca4("2415", 200)[:-1])
    zero, ninety = (2*section.solve(a)[1] for a in (0., 90.))
    found = point["thickness"]["zero_lift_alpha"]
    assert found["section"] == pytest.approx(-math.degrees(math.atan2(zero, ninety)), abs=1e-3)
    assert found["lattice"] == pytest.approx(-2.177, abs=.002)   # two rows; -2.077 in thin-section theory
    thin = wing.solve(dict(PLAIN, camber={"maximum": .02}, sections=[{"y": 0, "chord": 1}, {"y": 1e6, "chord": 1}],
                           lattice={"chordwise": 2, "spacing": "sections"}), found["lattice"])[0]
    assert abs(2*thin.sum()) < 1e-5                          # the lattice itself carries nothing at its angle
    for lowered, s in zip(point["thickness"]["incidence_lowered"], point["strips"]):
        cl = 2*s["circulation"]/s["chord"]
        thick_alpha = math.degrees(math.asin(cl/math.hypot(zero, ninety))-math.atan2(zero, ninety))
        # Near zero lift the lattice's section has the slope of a flat plate to second order in the camber.
        thin_alpha = found["lattice"]+math.degrees(math.asin(cl/(2*math.pi)))
        assert lowered == pytest.approx(thick_alpha-thin_alpha, abs=.02)


def test_one_way_layers_leave_the_thick_wing_alone():
    bare = solved(THICK)
    point = solved(dict(THICK, boundary_layer=LAYER))
    layer = point.pop("boundary_layer")
    assert point == bare
    assert layer["total_drag"] == pytest.approx(layer["profile_drag"]+point["far_field"]["drag"], rel=1e-12)
    for s, t in zip(layer["strips"], point["strips"]):
        assert s["lift_coefficient"] == pytest.approx(2*t["circulation"]/t["chord"], rel=1e-12)


def test_thickness_and_layers_together():
    bare, thin, both = solved(THICK), solved(dict(PLAIN, boundary_layer=COUPLED)), solved(dict(THICK, boundary_layer=COUPLED))
    coupling = both["boundary_layer"]["coupling"]
    assert coupling["converged"] and both["thickness"]["converged"]
    # The two section grids differ slightly, so this is not exact.
    assert coupling["one_way"]["far_field"]["lift"] == pytest.approx(bare["far_field"]["lift"], rel=1e-3)
    assert both["thickness"]["thin"] == thin["boundary_layer"]["coupling"]["one_way"]
    lifts = [p["far_field"]["lift"] for p in (thin, both, bare)]
    assert lifts == sorted(lifts) and lifts[0] < lifts[1] < lifts[2]
    assert all("incidence_lowered_by_thickness" not in s for s in thin["boundary_layer"]["strips"])
    for s in both["boundary_layer"]["strips"]:
        assert s["incidence_lowered_by_thickness"] < 0 < s["incidence_lowered"]-s["incidence_lowered_by_thickness"]


def test_a_failed_strip_keeps_its_own_thickness_and_borrows_only_the_layers_part():
    case = {"sections": [{"y": 0, "chord": 1}, {"y": 2, "chord": .002}], "lattice": {"chordwise": 2, "spanwise": 12},
            "thickness": .12, "boundary_layer": COUPLED}
    strips = solved(case)["boundary_layer"]
    end, inboard = strips["strips"][0], strips["strips"][1]
    assert end["failure"] and not inboard["failure"] and not strips["coupling"]["converged"]
    layers = [s["incidence_lowered"]-s["incidence_lowered_by_thickness"] for s in (end, inboard)]
    assert layers[0] == pytest.approx(layers[1], abs=1e-3)
    share = [s["incidence_lowered_by_thickness"]/s["lift_coefficient"] for s in (end, inboard)]
    assert share[0] == pytest.approx(share[1], rel=.01)    # about proportional to each strip's own lift
    assert abs(end["lift_coefficient"]-inboard["lift_coefficient"]) > .01


@pytest.mark.parametrize("case,message", [
    ({"beta": 3}, "beta"), ({"circulation": [.1]*16}, "prescribed"), ({"thickness": 0}, "thickness"), ({"thickness": .5}, "thickness"),
    ({"boundary_layer": dict(LAYER, section_thickness=.1)}, "must equal"), ({"camber": {"maximum": .3}}, "camber")])
def test_aero_wing_rejects_thickness_it_cannot_use(case, message):
    with pytest.raises(RuntimeError, match=message):
        solved({**THICK, **case})


@pytest.mark.parametrize("case, message", [
    ({"mach": 1.}, "mach"), ({"mach": -.1}, "mach"), ({"beta": 3}, "beta"), ({"circulation": [.1]*16}, "prescribed"),
    ({"boundary_layer": LAYER}, "incompressible")])
def test_aero_wing_rejects_a_mach_number_it_cannot_use(case, message):
    with pytest.raises(RuntimeError, match=message):
        solved({**PLAIN, "alpha": 2., "mach": .5, **case})


def test_a_mach_number_does_not_admit_more_camber():
    for mach in (0, .7):                                     # 0.25 times b is below the limit of 0.2
        with pytest.raises(RuntimeError, match="camber"):
            solved(dict(THICK, camber={"maximum": .25}, mach=mach))
        with pytest.raises(RuntimeError, match="camber"):    # a section's own camber too
            solved(dict(sections(thickness=(.12, .12), camber=({"maximum": 0.}, {"maximum": .25})), mach=mach))


def test_a_mach_number_raises_the_lift_and_says_where_the_flow_gets_fast():
    still, moving = (solved(dict(THICK, **extra), alpha=3.) for extra in ({}, {"mach": .5}))
    assert "mach" not in still
    assert 1.05 < moving["far_field"]["lift"]/still["far_field"]["lift"] < 1/math.sqrt(.75)
    assert moving["mach"]["critical_pressure"] == pytest.approx(-2.1334, abs=1e-4)
    assert not moving["mach"]["reaches_sound"]
    assert len(moving["mach"]["lowest_pressure"]) == len(moving["strips"])
    assert solved(dict(THICK, mach=.9), alpha=3.)["mach"]["reaches_sound"]


def sections(**at_tip):
    """PLAIN with other values at the tip than at the root: (root, tip) for each field."""
    return dict(PLAIN, sections=[{**s, **{k: v[i] for k, v in at_tip.items()}} for i, s in enumerate(PLAIN["sections"])])


def test_sections_that_vary_along_the_span():
    flat, curved = {"maximum": 0.}, {"maximum": .04}
    point = solved(sections(thickness=(.18, .12), camber=(flat, curved)), alpha=0.)
    thick = point["thickness"]
    # Every strip has the section at its middle, and both halves have the same ones.
    edges = -2*np.cos(np.pi*np.arange(9)/8)
    middle = np.abs(.5*(edges[1:]+edges[:-1]))/2
    assert thick["section_thickness"] == pytest.approx(.18-.06*middle, abs=1e-12)
    assert thick["zero_lift_alpha"]["lattice"] == thick["zero_lift_alpha"]["lattice"][::-1]
    assert thick["zero_lift_alpha"]["lattice"] == pytest.approx(2*middle*-2.177, abs=.02)     # in proportion to the camber
    # Camber at the tip only: the load is there as well.
    lift = [2*s["circulation"] for s in point["strips"]]
    assert lift == pytest.approx(lift[::-1], abs=1e-12) and lift[1] > lift[3] > 0
    # A section without its own value has the wing's.
    mixed = dict(PLAIN, thickness=.18, camber=curved, sections=[dict(PLAIN["sections"][0], camber=flat), dict(PLAIN["sections"][1], thickness=.12)])
    assert solved(mixed, alpha=0.) == point


def test_sections_that_vary_at_a_mach_number():
    b, flat, curved = .8, {"maximum": 0.}, {"maximum": .04}
    case = sections(thickness=(.18, .12), camber=(flat, curved), twist=(1., -2.))
    moving = solved(dict(case, mach=.6), alpha=3.)
    # The same wing stretched by hand and solved without a Mach number; each section keeps its thickness.
    by_hand = [dict(s, y=b*s["y"], z=b*s.get("z", 0.), twist=b*s["twist"], camber={"maximum": b*s["camber"]["maximum"]}) for s in case["sections"]]
    still = solved(dict(case, sections=by_hand), alpha=3*b)
    assert [s["circulation"]*b**2 for s in moving["strips"]] == pytest.approx([s["circulation"] for s in still["strips"]], rel=1e-9)
    assert moving["thickness"]["section_thickness"] == pytest.approx(still["thickness"]["section_thickness"], rel=1e-12)
    lowest = moving["mach"]["lowest_pressure"]
    assert lowest == pytest.approx(lowest[::-1], rel=1e-9)
    # The same section given twice is the section given once.
    twice, once = (solved(dict(c, mach=.6), alpha=3.) for c in (sections(thickness=(.12, .12), camber=(curved, curved)), dict(THICK, camber=curved)))
    assert twice["far_field"] == pytest.approx(once["far_field"], rel=1e-12)
    assert twice["mach"]["lowest_pressure"] == pytest.approx(once["mach"]["lowest_pressure"], rel=1e-12)


def test_the_lowest_pressure_is_that_of_each_strips_own_section():
    # A very long wing with one strip between each pair of sections: its strips are two-dimensional.
    def long(thickness):
        return {"sections": [{"y": 1e4*k, "chord": 1, "thickness": t} for k, t in enumerate(thickness)], "lattice": {"chordwise": 4, "spacing": "sections"}, "mach": .5}
    varying = solved(long((.18, .16, .14, .12)), alpha=3.)["mach"]["lowest_pressure"][3:]
    uniform = [solved(long((t,)*4), alpha=3.)["mach"]["lowest_pressure"][3] for t in (.17, .15, .13)]
    assert varying == pytest.approx(uniform, rel=2e-3)
    assert min(abs(a/b-1) for a, b in zip(uniform, uniform[1:])) > .01


def test_layers_on_sections_that_vary():
    layer = {k: v for k, v in LAYER.items() if k != "section_thickness"}
    case = dict(sections(thickness=(.18, .12)), boundary_layer=layer)
    drag = [s["profile_drag"] for s in solved(case, alpha=0.)["boundary_layer"]["strips"]]
    thick, thin = (solved(dict(THICK, thickness=t, boundary_layer=dict(LAYER, section_thickness=t)), alpha=0.)["boundary_layer"]["strips"][0]["profile_drag"]
                   for t in (.18, .12))
    assert drag == pytest.approx(drag[::-1], rel=1e-9)
    assert thin < drag[0] < drag[1] < drag[2] < drag[3] < thick


@pytest.mark.parametrize("case,message", [
    (dict(sections(thickness=(.18, .12)), boundary_layer=LAYER), "section_thickness"),
    (dict(PLAIN, boundary_layer={"reynolds": 3e6}), "section_thickness"),
    (dict(PLAIN, sections=[dict(PLAIN["sections"][0], thickness=.12), PLAIN["sections"][1]]), "every section"),
    (dict(sections(thickness=(.18, .12)), beta=3), "beta"),
    (sections(camber=({"maximum": .02, "position": 1.}, {"maximum": .02})), "position"),
    (sections(thickness=(.18, .5)), "thickness"),
    # These are in range at the middle of every strip.
    (dict(sections(thickness=(.12, -.01)), lattice={"chordwise": 2, "spanwise": 2}), "thickness"),
    (dict(sections(thickness=(.12, .12)), thickness=.9), "thickness")])
def test_aero_wing_rejects_sections_it_cannot_use(case, message):
    with pytest.raises(RuntimeError, match=message):
        solved(case)


def test_lift_beyond_the_section_is_a_failure_not_a_crash():
    case = {"sections": [{"y": k, "chord": 1} for k in range(3)], "lattice": {"chordwise": 1, "spacing": "sections"},
            "circulation": [.1, 5., 5., .1]}
    s = strips(case, alpha=0.)[1]["strips"]
    assert s[1]["failure"]["reason"] == "the section cannot carry this lift" and s[1]["section_alpha"] is None
    assert s[0]["failure"] is None


@pytest.mark.parametrize("case,layer,message", [
    ({"beta": 3}, {}, "beta"), ({}, {"reynolds": 0}, "Reynolds"), ({}, {"section_thickness": 0}, "thickness"),
    ({}, {"trip_x_over_c": .99}, "trip"), ({}, {"section_panels": 401}, "even"), ({}, {"section_panels": 2**32+400}, "even"),
    ({}, {"drag_station_x_over_c": 1}, "station"), ({}, {"turbulent_model": "other"}, "turbulent_model"),
    ({}, {"transition_length_over_c": -1}, "length"), ({}, {"transition": {"n_critical": 0}}, "amplification"),
    ({}, {"coupling": "two_way"}, "coupling"), ({}, {"coupling": "displacement", "drag_station_x_over_c": .98}, "trailing edge"),
    ({}, {"coupling": "displacement", "turbulent_model": "head"}, "energy_shear_lag"),
    ({"circulation": [.1]*16}, {"coupling": "displacement"}, "prescribed"), ({"beta": 3}, {"coupling": "displacement"}, "beta"),
    ({}, {"trip": .05}, "no field"), ({}, {"transition": {"ncrit": 9}}, "no field"), ({}, {"reynolds": 1e12}, "Reynolds")])
def test_aero_wing_rejects_bad_layers(case, layer, message):
    with pytest.raises(RuntimeError, match=message):
        wing.run(aero_wing(), {**PLAIN, "alpha": 2., **case, "boundary_layer": {**LAYER, **layer}})
