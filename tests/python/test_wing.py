"""The independent finite-wing references in aeroflow.wing, and the wing case schema."""
import json
import math
import os
from pathlib import Path
import subprocess

import jsonschema
import numpy as np
import pytest

from aeroflow import wing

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


def test_wing_guide_lists_every_schema_field():
    schema = json.loads((ROOT/"schemas/wing.schema.json").read_text(encoding="utf-8"))
    guide = (ROOT/"docs/guide/wing.md").read_text(encoding="utf-8")
    names = set(schema["properties"])
    for block in ("sections", "camber", "lattice"):
        props = schema["properties"][block]
        names |= set((props.get("items", props))["properties"])
    missing = sorted(n for n in names if f"`{n}`" not in guide)
    assert not missing, missing


def aero_wing():
    # AERO_SOLVE selects the build; aero-wing sits beside it.
    solve = Path(os.environ.get("AERO_SOLVE", ROOT/"build/msvc/Release/aero-solve.exe"))
    path = solve.with_name(solve.name.replace("aero-solve", "aero-wing"))
    if not path.exists():
        pytest.skip(f"aero-wing not built at {path}")
    return path.resolve()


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
