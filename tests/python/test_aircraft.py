"""`aero-aircraft`: the case format, and the example against the independent lattice. The limits are in verification/aircraft/."""
import json
import os
from pathlib import Path

import jsonschema
import numpy as np
import pytest

from aeroflow import aircraft, wing

ROOT = Path(__file__).resolve().parents[2]
EXAMPLE = json.loads((ROOT/"examples/aircraft.json").read_text(encoding="utf-8"))
PLATE = {"name": "plate", "sections": [{"y": 0, "chord": 1}, {"y": 1, "chord": 1}], "lattice": {"chordwise": 1, "spanwise": 4}}
FIN = dict(PLATE, name="fin", vertical=True, lattice={"chordwise": 1, "spanwise": 3})
AWAY = dict(FIN, position=[3, 0, .5])


def program():
    solve = Path(os.environ.get("AERO_SOLVE", ROOT/"build/msvc/Release/aero-solve.exe"))
    path = solve.with_name(solve.name.replace("aero-solve", "aero-aircraft"))
    if not path.exists():
        pytest.skip(f"aero-aircraft not built at {path}")
    return path.resolve()


def solved(case):
    return aircraft.run(program(), case)["points"][0]


def test_the_example_matches_the_schema():
    validator = jsonschema.Draft202012Validator(json.loads((ROOT/"schemas/aircraft.schema.json").read_text(encoding="utf-8")))
    validator.validate(EXAMPLE)
    validator.validate({"surfaces": [FIN], "alpha": 0})
    validator.validate({**EXAMPLE, "derivatives": True, "trim": {"surface": "tailplane", "lift": .5}})
    held = [dict(PLATE, circulation=[.1]*4)]
    validator.validate({"surfaces": held, "alpha": 1, "derivatives": False})
    for bad in ({"surfaces": held, "alpha": 1, "derivatives": True}, {"surfaces": held, "alpha": 1, "trim": {"surface": "plate", "lift": .5}}):
        assert not validator.is_valid(bad), bad
    validator.validate({"surfaces": [PLATE, dict(FIN, joined_to="plate")], "alpha": 0})
    validator.validate({"surfaces": [dict(PLATE, lattice={"spanwise": 3, "spacing": "sections"})], "alpha": 0})
    for bad in ({"trim": {"surface": "tailplane"}}, {"trim": {"surface": "tailplane", "lift": .5, "moment": 0}}, {"mach": .5}, {"surfaces": []}, {"reference": {"area": 1}}, {"surfaces": [dict(PLATE, thickness=.12)]},
                {"surfaces": [dict(PLATE, joined_to="fin")]}, {"surfaces": [PLATE, dict(FIN, joined_to="plate", setting=2)]},
                {"surfaces": [dict(PLATE, lattice={"spanwise": 3})]}, {"surfaces": [{k: v for k, v in PLATE.items() if k != "name"}]}):
        assert not validator.is_valid({**EXAMPLE, **bad}), bad


def test_the_guide_lists_every_schema_field():
    schema = json.loads((ROOT/"schemas/aircraft.schema.json").read_text(encoding="utf-8"))
    guide = (ROOT/"docs/guide/aircraft.md").read_text(encoding="utf-8")
    surface = schema["properties"]["surfaces"]["items"]["properties"]
    blocks = [schema, schema["properties"]["reference"], schema["properties"]["trim"], {"properties": surface}, surface["sections"]["items"], surface["camber"], surface["lattice"]]
    missing = sorted({name for b in blocks for name in b["properties"] if f"`{name}`" not in guide})
    assert not missing, missing


def test_the_example_against_the_independent_lattice():
    small = [dict(s, lattice={"chordwise": 2, "spanwise": n}) for s, n in zip(EXAMPLE["surfaces"], (16, 10, 5))]
    case = dict(EXAMPLE, surfaces=small, alpha=4., beta=5., reference={"area": 50., "chord": 2., "span": 20.})
    mine, theirs = solved(case), aircraft.solve(case, 4., 5.)
    for key in ("lift", "drag", "side"):
        assert mine["far_field"][key] == pytest.approx(theirs["far_field"][key], rel=1e-10)
    for one, other in zip(mine["surfaces"], theirs["surfaces"]):
        assert one["moment"] == pytest.approx(list(other["moment"]), abs=1e-12)
        assert one["near_field"] == pytest.approx(other["near_field"], abs=1e-12)
    # The fin turns the nose into the wind from the right, and its load carries over to the tailplane above it.
    assert mine["surfaces"][2]["near_field"]["side"] < 0 and mine["surfaces"][2]["moment"][2] < 0
    load = [s["circulation"] for s in mine["surfaces"][1]["strips"]]
    assert load[5] > 2*load[4]


def test_the_reference_is_the_first_surface():
    one = aircraft.run(program(), {"surfaces": [PLATE, AWAY], "alpha": 3})
    assert one["reference"] == {"area": 2., "chord": 1., "span": 2., "point": [0., 0., 0.]}
    other = aircraft.run(program(), {"surfaces": [PLATE, AWAY], "alpha": 3, "reference": {"area": 4., "chord": 2., "span": 1.}})
    a, b = one["points"][0], other["points"][0]
    assert b["far_field"]["lift"] == pytest.approx(a["far_field"]["lift"]/2, rel=1e-13)
    assert b["moment"][1] == pytest.approx(a["moment"][1]/4, rel=1e-13)


def test_derivatives_are_those_of_separate_runs():
    tail = dict(PLATE, name="tail", position=[5, 0, .5])
    case = {"surfaces": [PLATE, tail, dict(FIN, position=[5, 0, .5], joined_to="tail")], "alpha": [1, 3], "beta": 1, "moment_reference": [.3, 0, .1],
            "reference": {"area": 2, "chord": 2, "span": 2}}
    plain, full = aircraft.run(program(), case), aircraft.run(program(), dict(case, derivatives=True))
    for point in full["points"]:
        slopes, neutral = point.pop("derivatives"), point.pop("neutral_point")
        up, down = (solved(dict(case, alpha=point["alpha"]+h)) for h in (.01, -.01))
        assert slopes["alpha"]["moment"] == pytest.approx([(a-b)/.02 for a, b in zip(up["moment"], down["moment"])], abs=1e-11)
        up, down = (solved(dict(case, alpha=point["alpha"], surfaces=[PLATE, dict(tail, setting=h), case["surfaces"][2]])) for h in (.01, -.01))
        assert slopes["setting"]["tail"]["far_field"]["lift"] == pytest.approx((up["far_field"]["lift"]-down["far_field"]["lift"])/.02, rel=1e-9)
        assert set(slopes["setting"]) == {"plate", "tail"}      # the fin is joined to the tail
        assert neutral["behind_reference"] == pytest.approx((neutral["x"]-.3)/2, rel=1e-12) and neutral["x"] > 1
    assert full == plain


def test_a_trimmed_state():
    tail = dict(PLATE, name="tail", position=[5, 0, .5], setting=1)
    case = {"surfaces": [dict(PLATE, camber={"maximum": .02, "position": .4}), tail], "alpha": 7, "moment_reference": [.5, 0, 0]}
    found = aircraft.run(program(), dict(case, trim={"surface": "tail", "lift": .4}))["trim"]
    assert found["surface"] == "tail" and found["point"]["far_field"]["lift"] == pytest.approx(.4, abs=1e-10)
    again = solved(dict(case, alpha=found["point"]["alpha"], surfaces=[case["surfaces"][0], dict(tail, setting=found["setting"])]))
    assert again["far_field"]["lift"] == pytest.approx(.4, abs=1e-10) and again["moment"][1] == pytest.approx(0, abs=1e-10)


def test_a_fin_alone_has_no_neutral_point():
    assert solved({"surfaces": [FIN], "alpha": 0, "derivatives": True})["neutral_point"] is None


def test_the_neutral_point_does_not_depend_on_the_reference_area():
    def at(area):
        return solved({"surfaces": [PLATE], "alpha": 2, "derivatives": True, "reference": {"area": area, "chord": 1, "span": 1}})["neutral_point"]["x"]
    assert at(1e12) == pytest.approx(at(1), rel=1e-9) == pytest.approx(at(1e-6), rel=1e-9)


def test_the_total_moment_is_that_of_all_surfaces():
    point = solved(dict(EXAMPLE, alpha=4., beta=5.))
    parts = [s["moment"] for s in point["surfaces"]]
    assert point["moment"] == pytest.approx([sum(m) for m in zip(*parts)], abs=1e-14) and abs(parts[1][1]) > .1


def test_a_fin_joined_to_a_plate_carries_load_to_its_foot():
    def root(**more):
        strips = solved({"surfaces": [dict(PLATE, lattice={"chordwise": 2, "spanwise": 20}), dict(FIN, lattice={"chordwise": 2, "spanwise": 10}, **more)],
                         "alpha": 0, "beta": 5})["surfaces"][1]["strips"]
        return strips[0]["circulation"]/max(s["circulation"] for s in strips)
    assert root(joined_to="plate") > .9 and root(position=[0, 0, 5]) < .5


def test_joined_surfaces_share_the_force_on_their_edge():
    # With a fin above and one below the tailplane: the program as the independent lattice, for each surface.
    half = {"sections": [{"y": 0, "chord": 1}, {"y": .8, "x_leading": .2, "chord": .7}], "lattice": {"chordwise": 2, "spanwise": 4}, "vertical": True, "joined_to": "plate"}
    below = dict(half, sections=[{"y": 0, "x_leading": -.1, "chord": .8}, {"y": .6, "chord": 1}], name="below", position=[0, 0, -.6])
    case = {"surfaces": [dict(PLATE, lattice={"chordwise": 2, "spanwise": 8}, setting=3), dict(half, name="above"), below], "alpha": 4, "beta": 5,
            "reference": {"area": 2., "chord": 1., "span": 2.}, "moment_reference": [.2, 0, .1]}
    mine, theirs = solved(case), aircraft.solve(case, 4., 5.)
    for one, other in zip(mine["surfaces"], theirs["surfaces"], strict=True):
        assert one["near_field"] == pytest.approx(other["near_field"], abs=1e-13) and one["moment"] == pytest.approx(list(other["moment"]), abs=1e-13)
    for key, whole in mine["near_field"].items():
        assert sum(s["near_field"][key] for s in mine["surfaces"]) == pytest.approx(whole, abs=1e-14)


def test_a_prescribed_circulation_is_used():
    free = solved({"surfaces": [PLATE], "alpha": 3})
    load = [s["circulation"] for s in free["surfaces"][0]["strips"]]
    again = solved({"surfaces": [dict(PLATE, circulation=load)], "alpha": 3})
    assert again["near_field"] == pytest.approx(free["near_field"], rel=1e-12, abs=1e-15)
    double = solved({"surfaces": [dict(PLATE, circulation=[2*v for v in load])], "alpha": 3})
    assert double["far_field"]["drag"] == pytest.approx(4*free["far_field"]["drag"], rel=1e-12)


def test_the_continuous_wake():
    # 1 all along the sheet, that of a vortex pair far away, and Prandtl's table of the interference factor.
    assert aircraft.wake_of_elliptic_load(np.array([-.3, 0., .4]), 1e-12) == pytest.approx(1., abs=1e-9)
    assert aircraft.wake_of_elliptic_load(0., 50.) == pytest.approx(1/(8*50**2), rel=1e-3)
    for gap, factor in ((.1, .655), (.2, .485), (.3, .370), (.5, .230)):
        assert aircraft.biplane_factor(gap) == pytest.approx(factor, abs=3e-3)


def test_a_half_lattice_starts_at_the_root():
    half = wing.lattice({"sections": FIN["sections"], "lattice": {"spanwise": 6, "chordwise": 1}}, half=True)
    assert half.nodes[0, 0, 1] == 0 and half.nodes[0, -1, 1] == pytest.approx(1) and half.span == 1 and half.area == pytest.approx(1)


@pytest.mark.parametrize("change,message", [
    ({"surfaces": []}, "at least one surface"), ({"surfaces": [PLATE, PLATE]}, "two surfaces"), ({"mach": .5}, "mach"),
    ({"surfaces": [dict(PLATE, thickness=.12)]}, "thickness"), ({"surfaces": [dict(PLATE, vertikal=True)]}, "vertikal"),
    ({"surfaces": [dict(PLATE, sections=[{"y": 0, "chord": 1, "thickness": .1}, {"y": 1, "chord": 1}])]}, "thickness"),
    ({"surfaces": [dict(PLATE, lattice={"spanwise": 5})]}, '"plate".*even'), ({"surfaces": [dict(FIN, lattice={"spanwise": 0})]}, "spanwise"),
    ({"surfaces": [dict(PLATE, setting=100)]}, "setting"), ({"reference": {"area": 0, "chord": 1, "span": 1}}, "reference"),
    ({"alpha": []}, "alpha"), ({"surfaces": [dict(PLATE, circulation=[1.])]}, "one value per panel"),
    ({"surfaces": [dict(PLATE, circulation=[.1]*4)], "derivatives": True}, "cannot be prescribed"),
    ({"trim": {"surface": "tail", "lift": .5}}, 'no surface called "tail"'), ({"surfaces": [PLATE, AWAY], "trim": {"surface": "fin", "lift": .5}}, "vertical"),
    ({"trim": {"surface": "plate", "lift": .5}}, "no trimmed state"), ({"trim": {"surface": "plate"}}, "lift"),
    ({"trim": {"surface": "plate", "lift": .5, "speed": 1}}, "speed"),
    ({"surfaces": [PLATE, FIN]}, '"joined_to": "plate"'), ({"surfaces": [PLATE, dict(FIN, position=[0, .2, -.3])]}, "passes through"),
    ({"surfaces": [PLATE, dict(FIN, joined_to="plate"), dict(PLATE, name="upper", position=[0, 0, 1])]}, '"upper".*one end only'), ({"surfaces": [PLATE, dict(FIN, joined_to="tail")]}, "tail"),
    ({"surfaces": [dict(PLATE, lattice={"spanwize": 4})]}, "spanwize"), ({"surfaces": [dict(PLATE, camber={"maximum": .02, "positon": .3})]}, "positon"),
    ({"surfaces": [dict(PLATE, position=[0, 0, 1, 5])]}, "three numbers"), ({"moment_reference": [0, 0]}, "three numbers"),
    ({"surfaces": [PLATE, dict(FIN, joined_to="plate", camber={"maximum": .02, "position": .4}, lattice={"chordwise": 1, "spanwise": 3}, sections=[{"y": 0, "chord": 1, "twist": 2}, {"y": 1, "chord": 1}])]}, "without camber and twist at the joint"),
    ({"surfaces": [PLATE, dict(PLATE, name="rear", position=[.5, 0, 0])]}, "touch or pass through"), ({"surfaces": [FIN, dict(FIN, name="dorsal", position=[.5, 0, .3])]}, "passes through"),
    ({"surfaces": [PLATE, dict(FIN, joined_to="plate"), dict(FIN, name="twin", joined_to="plate", sections=[{"y": 0, "chord": 1}, {"y": .6, "chord": 1}])]}, "same side"),
    ({"surfaces": {"a": PLATE}}, "list"), ({"surfaces": [dict(PLATE, name="")]}, "name"), ({"surfaces": [PLATE, dict(PLATE, name="twin")]}, "same place"),
    ({"surfaces": [dict(PLATE, circulation=[.1]*4), AWAY]}, "every surface"), ({"surfaces": [dict(PLATE, circulation=[.1]*4)], "alpha": [1, 2]}, "single alpha"),
    ({"surfaces": [dict(PLATE, lattice={"chordwise": 64, "spanwise": 100}), dict(AWAY, lattice={"chordwise": 64, "spanwise": 100})]}, "8192")])
def test_the_program_refuses(change, message):
    with pytest.raises(RuntimeError, match=message):
        solved({"surfaces": [PLATE], "alpha": 2, **change})
