"""Predicted transition through aero-solve: schema, outputs and failures."""
import copy
import csv
import json
import os
from pathlib import Path
import subprocess

import jsonschema
import pytest

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT/"verification/joukowski/free-transition.json"


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def executable(name):
    # AERO_SOLVE selects the build; aero-verify sits beside it.
    solve = Path(os.environ.get("AERO_SOLVE", ROOT/"build/msvc/Release/aero-solve.exe"))
    path = solve.with_name(solve.name.replace("aero-solve", name))
    if not path.exists():
        pytest.skip(f"{name} not built at {path}")
    return path.resolve()


def solve(case, out):
    path = out.with_suffix(".json")
    path.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([executable("aero-solve"), "--case", path, "--out", out], capture_output=True, text=True)
    return proc.returncode, load(out/"result.json")


def test_schema_rules():
    validator = jsonschema.Draft202012Validator(load(ROOT/"schemas/case.schema.json"))
    case = load(CASE)
    validator.validate(case)
    layer = case["boundary_layer"]
    del layer["trip_x_over_c"]
    validator.validate(case)                       # free transition needs no trip
    layer["trip_s_over_c"] = 0.1
    validator.validate(case)
    layer["trip_x_over_c"] = 0.3
    assert not validator.is_valid(case)            # at most one trip
    del layer["trip_x_over_c"], layer["trip_s_over_c"]
    for bad in ({"n_critical": 0}, {"n_critical": -1}, {"amplification_shape": "other"},
                {"at_laminar_separation": "ignore"}, {"unknown": 1}):
        layer["transition"] = bad
        assert not validator.is_valid(case), bad
    layer["transition"] = {}
    validator.validate(case)
    for method in ("one_way_fixed_trip", "one_way_thwaites"):
        other = copy.deepcopy(case)
        other["boundary_layer"]["method"] = method
        other["boundary_layer"].pop("transition_length_over_c")
        other["boundary_layer"]["trip_s_over_c"] = 0.1
        if method=="one_way_thwaites":
            del other["boundary_layer"]["trip_s_over_c"]
        assert not validator.is_valid(other), method    # transition settings only here
    # Wake displacement accepts the predicted onset as it does a fixed trip.
    case["wake"]["displacement"] = {"length_over_c": 1, "normal_speed": [0.]*4, "decay_length_over_c": 0.5}
    validator.validate(case)


def test_outputs_and_causes(tmp_path):
    code, result = solve(load(CASE), tmp_path/"run")
    assert code==0 and "one_way_envelope_transition_diagnostic" in result["validity_flags"]
    plan = load(tmp_path/"run/transition.json")
    layer = load(tmp_path/"run/boundary_layer.json")
    # The trip at x/c = 0.33 lies between the two predicted onsets.
    assert plan["upper"]["transition_cause"]=="amplification"
    assert plan["lower"]["transition_cause"]=="trip"
    assert plan["upper"]["predicted_transition_x_over_c"] < 0.33 < plan["lower"]["predicted_transition_x_over_c"]
    assert abs(plan["lower"]["transition_x_over_c"]-0.33) < 1e-12
    assert plan["upper"]["amplification_at_transition"]==pytest.approx(9, abs=1e-9)
    for side in ("upper", "lower"):
        for key, value in plan[side].items():
            assert layer[side][key]==value, (side, key)
    rows = list(csv.DictReader(open(tmp_path/"run/boundary_layer.csv", encoding="utf-8")))
    # The N column replays exactly on the station edge speeds before the onset.
    for side in ("upper", "lower"):
        branch = [r for r in rows if r["branch"]==side]
        onset = layer[side]["transition_s_over_c"]*load(CASE)["reference"]["length"]
        laminar = [r for r in branch if float(r["s"]) < onset]
        assert all(r["amplification"] for r in laminar) and not branch[-1]["amplification"]
        stations = [float(r["s"]) for r in laminar]+[float(r["s"]) for r in branch if float(r["s"])>onset][:1]
        speeds = [float(r["edge_speed"]) for r in laminar]+[float(r["edge_speed"]) for r in branch if float(r["s"])>onset][:1]
        replay = subprocess.run([executable("aero-verify"), "--envelope"], capture_output=True, text=True, check=True,
                                input=json.dumps(dict(stations=stations, speed=speeds,
                                                      kinematic_viscosity=layer["kinematic_viscosity"])))
        n = [s["n"] for s in json.loads(replay.stdout)["states"]]
        for row, value in zip(laminar, n):
            assert float(row["amplification"])==pytest.approx(value, rel=1e-12, abs=1e-12)


def test_failure_still_reports_the_onsets(tmp_path):
    case = load(CASE)
    del case["boundary_layer"]["trip_x_over_c"]
    # Lower Reynolds number: both sides separate before N reaches 9.
    case["freestream"]["dynamic_viscosity"] *= 40
    code, result = solve(case, tmp_path/"fail")
    assert code==1 and result["status"]=="failed"
    assert result["failure"]["code"]=="boundary_layer"
    assert "laminar separation before predicted transition" in result["failure"]["message"]
    plan = load(tmp_path/"fail/transition.json")
    assert {plan[s]["transition_cause"] for s in ("upper", "lower")}=={"laminar_separation"}
    assert all(plan[s]["amplification_at_laminar_separation"] < 9 for s in ("upper", "lower"))
    # An onset that does not happen is written as null in both coordinates, not left out.
    for side in ("upper", "lower"):
        assert plan[side]["predicted_transition_s_over_c"] is None
        assert "predicted_transition_x_over_c" in plan[side] and plan[side]["predicted_transition_x_over_c"] is None
    case["boundary_layer"]["transition"]["at_laminar_separation"] = "transition"
    code, result = solve(case, tmp_path/"switch")
    assert code==0 and result["status"]=="converged"
    assert load(tmp_path/"switch/transition.json")["upper"]["transition_cause"]=="laminar_separation"
    assert "transition_at_laminar_separation" in result["validity_flags"]
    assert result["validity_flags"].count("transition_at_laminar_separation")==1
    assert not (tmp_path/"switch/laminar_layer.csv").exists()


def test_a_stopped_layer_writes_the_laminar_one(tmp_path):
    """A layer that stops also writes one_way_thwaites' laminar layer on the same wall speeds,
    byte for byte what a one_way_thwaites run of the case writes as boundary_layer.csv/.json."""
    case = load(CASE)
    del case["boundary_layer"]["trip_x_over_c"]
    case["freestream"]["dynamic_viscosity"] *= 40
    code, result = solve(case, tmp_path/"fail")
    assert code==1 and result["failure"]["code"]=="boundary_layer"
    assert not (tmp_path/"fail/boundary_layer.csv").exists()
    thwaites = copy.deepcopy(case)
    thwaites["boundary_layer"] = {"method": "one_way_thwaites", "station_stride": case["boundary_layer"]["station_stride"]}
    code, _ = solve(thwaites, tmp_path/"thwaites")
    assert code==0
    for suffix in (".csv", ".json"):
        assert (tmp_path/"fail"/f"laminar_layer{suffix}").read_bytes()==(tmp_path/"thwaites"/f"boundary_layer{suffix}").read_bytes()
    meta = load(tmp_path/"fail/laminar_layer.json")
    assert meta["method"]=="one_way_thwaites"
    assert {meta[s]["termination"] for s in ("upper", "lower")}=={"separation_criterion"}
