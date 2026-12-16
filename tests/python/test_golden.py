"""Native outputs of the shipped cases must not change during refactoring.

The stored files are regression references from the MSVC Release build. They
are not accuracy references. Set AERO_GOLDEN_RTOL (for example 1e-6) when
comparing a different compiler, which also ignores iteration counts. Set
AERO_SOLVE to select the executable.
"""
import json
import os
from pathlib import Path
import re
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[2]
CASES = {"cylinder": "cylinder/case.json", "joukowski": "joukowski/case.json",
         "fixed-trip": "joukowski/fixed-trip.json", "free-transition": "joukowski/free-transition.json"}
NUMBER = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
# Build metadata, free to change without a change in the numerics.
REVISION = re.compile(r'"solver_revision": "[^"]*"')
# Rounding can change when a linear solve stops by an iteration or two.
ITERATIONS = re.compile(r'"iterations": \d+')


def executable():
    path = Path(os.environ.get("AERO_SOLVE", ROOT/"build/msvc/Release/aero-solve.exe"))
    if not path.exists():
        pytest.skip(f"native solver not built at {path}")
    return path.resolve()


def compare(actual, expected, rtol, name):
    actual, expected = (REVISION.sub("", s) for s in (actual, expected))
    if not rtol:
        for i, (a, b) in enumerate(zip(actual.splitlines(), expected.splitlines()), 1):
            assert a == b, f"{name}:{i}"
        assert actual == expected, name
        return
    actual, expected = (ITERATIONS.sub("", s) for s in (actual, expected))
    assert NUMBER.sub("#", actual) == NUMBER.sub("#", expected), f"{name}: structure differs"
    for a, b in zip(NUMBER.findall(actual), NUMBER.findall(expected), strict=True):
        assert float(a) == pytest.approx(float(b), rel=rtol, abs=rtol), name


@pytest.mark.parametrize("name", CASES)
def test_shipped_case_is_unchanged(name, tmp_path):
    out = tmp_path/name
    subprocess.run([executable(), "--case", ROOT/"verification"/CASES[name], "--out", out],
                   check=True, capture_output=True)
    references = sorted((ROOT/"tests/golden"/name).iterdir())
    assert references
    rtol = float(os.environ.get("AERO_GOLDEN_RTOL", 0))
    for reference in references:
        compare((out/reference.name).read_text(encoding="utf-8"),
                reference.read_text(encoding="utf-8"), rtol, f"{name}/{reference.name}")


def test_airfoil_uses_the_focal_fit_unless_told_otherwise(tmp_path):
    case = json.loads((ROOT/"verification/joukowski/case.json").read_text(encoding="utf-8"))
    del case["solver"]["wall_velocity_fit"]
    (tmp_path/"case.json").write_text(json.dumps(case), encoding="utf-8")
    subprocess.run([executable(), "--case", tmp_path/"case.json", "--out", tmp_path/"out"],
                   check=True, capture_output=True)
    found = json.loads((tmp_path/"out/diagnostics.json").read_text(encoding="utf-8"))
    assert found["wall_velocity_fit"] == "focal_nose"


def test_comparison_detects_a_last_digit_change():
    with pytest.raises(AssertionError):
        compare('{"lift": 0.5938}', '{"lift": 0.5939}', 0, "probe")
    compare('{"lift": 1.0}', '{"lift": 1.0000000001}', 1e-9, "probe")
    with pytest.raises(AssertionError):
        compare('{"lift": 1.0}', '{"lift": 1.001}', 1e-9, "probe")


def test_iteration_count_is_ignored_only_with_a_tolerance():
    compare('{"iterations": 372}', '{"iterations": 373}', 1e-6, "probe")
    with pytest.raises(AssertionError):
        compare('{"iterations": 372}', '{"iterations": 373}', 0, "probe")
