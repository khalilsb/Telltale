"""A refined region: bad ones are refused in every build, good ones need AMReX."""
import json
import subprocess

import jsonschema
import pytest

from test_golden import ROOT, executable

REGION = dict(lower=[-3, -1.5], upper=[3, 1.5])


def make_case(region=REGION, shift=(0, 0), cells=80):
    case = json.loads((ROOT/"verification/joukowski/case.json").read_text(encoding="utf-8"))
    case["grid"] = dict(cells=[cells, cells], translation_fraction=list(shift), refined_region=region)
    return case


def run(tmp_path, case):
    config, out = tmp_path/"case.json", tmp_path/"out"
    config.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([executable(), "--case", config, "--out", out], capture_output=True, text=True)
    return proc, out


def test_schema_needs_both_corners():
    validator = jsonschema.Draft202012Validator(
        json.loads((ROOT/"schemas/case.schema.json").read_text(encoding="utf-8")))
    validator.validate(make_case())
    assert not validator.is_valid(make_case(region=dict(lower=[-3, -1.5])))


def test_cylinder_has_no_region(tmp_path):
    case = json.loads((ROOT/"verification/cylinder/case.json").read_text(encoding="utf-8"))
    case["grid"]["refined_region"] = REGION
    schema = json.loads((ROOT/"schemas/case.schema.json").read_text(encoding="utf-8"))
    assert not jsonschema.Draft202012Validator(schema).is_valid(case)
    proc, _ = run(tmp_path, case)
    assert proc.returncode == 2 and "refined_region requires an airfoil case" in proc.stderr


@pytest.mark.parametrize("change, message", [
    (dict(region=dict(lower=[-3, -1.5], upper=[6, 1.5])), "a margin of two inside the box"),
    (dict(region=dict(lower=[-3, -1.5], upper=[1.5, 1.5])), "five fine cells beyond the airfoil"),
    (dict(shift=(0, .5)), "the chord line must lie on a coarse grid line"),
    (dict(shift=(0, 8e-10)), "the chord line must lie on a coarse grid line"),
    (dict(cells=81), "the cell counts must be even"),
], ids=["outside the box", "cuts the airfoil", "chord between lines", "chord almost on a line", "odd cells"])
def test_bad_regions_are_refused(tmp_path, change, message):
    proc, out = run(tmp_path, make_case(**change))
    assert proc.returncode == 2 and message in proc.stderr, proc.stderr
    assert not out.exists()


def test_displacement_is_refused(tmp_path):
    case = make_case()
    case["wall_normal_speed"] = [0.]*case["geometry"]["panels"]
    proc, _ = run(tmp_path, case)
    assert proc.returncode == 2 and "displacement needs a uniform grid" in proc.stderr, proc.stderr


def test_region_runs_or_names_the_missing_option(tmp_path):
    proc, out = run(tmp_path, make_case())
    if proc.returncode == 2:
        assert "TELLTALE_AMREX=ON" in proc.stderr, proc.stderr
        return
    assert proc.returncode == 0, proc.stderr
    diagnostics = json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))
    assert diagnostics["interface_mass_imbalance"] < 1e-10
    assert diagnostics["circulation"] == pytest.approx(diagnostics["analytic_circulation"], rel=2e-3)
