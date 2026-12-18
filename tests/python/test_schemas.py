import json
from copy import deepcopy
from pathlib import Path

import jsonschema


ROOT = Path(__file__).resolve().parents[2]


def load_json(relative_path: str) -> dict:
    with (ROOT / relative_path).open(encoding="utf-8") as stream:
        return json.load(stream)


def test_cylinder_case_matches_versioned_schema() -> None:
    schema = load_json("schemas/case.schema.json")
    case = load_json("verification/cylinder/case.json")
    jsonschema.Draft202012Validator(schema).validate(case)


def test_failure_result_requires_diagnostic_record() -> None:
    schema = load_json("schemas/result.schema.json")
    result = {
        "schema_version": "1.0",
        "case_id": "example",
        "status": "failed",
        "solver_revision": "uncommitted",
        "convergence": {
            "iterations": 2,
            "outer_residual": 1.0,
            "global_mass_imbalance": 0.1,
        },
        "validity_flags": [],
        "coefficients": {"lift": 0.0, "drag_pressure": 0.0, "moment": 0.0},
    }
    errors = list(jsonschema.Draft202012Validator(schema).iter_errors(result))
    assert any("failure" in error.message for error in errors)


def test_lifting_case_requires_wake_definition() -> None:
    validator = jsonschema.Draft202012Validator(load_json("schemas/case.schema.json"))
    case = load_json("verification/joukowski/case.json")
    validator.validate(case)
    del case["wake"]
    assert not validator.is_valid(case)


def test_compressible_case_requires_sound_speed() -> None:
    schema = load_json("schemas/case.schema.json")
    case = deepcopy(load_json("verification/cylinder/case.json"))
    case["physics"]["flow_model"] = "isentropic_full_potential"
    errors = list(jsonschema.Draft202012Validator(schema).iter_errors(case))
    assert any("sound_speed" in error.message for error in errors)


def test_one_way_laminar_requires_incompressible_airfoil_and_positive_stride() -> None:
    validator = jsonschema.Draft202012Validator(load_json("schemas/case.schema.json"))
    case = load_json("verification/joukowski/case.json")
    case["boundary_layer"] = {"method": "one_way_thwaites"}
    validator.validate(case)
    cylinder = load_json("verification/cylinder/case.json")
    cylinder["boundary_layer"] = case["boundary_layer"].copy()
    assert not validator.is_valid(cylinder)
    case["boundary_layer"]["station_stride"] = 0
    assert not validator.is_valid(case)
    case["boundary_layer"]["station_stride"] = 2
    case["physics"]["viscous_interaction"] = True
    assert not validator.is_valid(case)


def test_fixed_trip_requires_positive_distance_and_one_way_flow() -> None:
    validator = jsonschema.Draft202012Validator(load_json("schemas/case.schema.json"))
    validator.validate(load_json("verification/joukowski/fixed-trip.json"))
    case = load_json("verification/joukowski/case.json")
    layer = case["boundary_layer"] = {"method": "one_way_fixed_trip"}
    assert not validator.is_valid(case)
    for value in (-1, 0, "0.1"):
        layer["trip_s_over_c"] = value
        assert not validator.is_valid(case)
    layer["trip_s_over_c"] = 0.1
    validator.validate(case)
    for length in (-0.1, "0.01", True):
        layer["transition_length_over_c"] = length
        assert not validator.is_valid(case)
    for length in (0, 0.01):
        layer["transition_length_over_c"] = length
        validator.validate(case)
    case["physics"]["viscous_interaction"] = True
    assert not validator.is_valid(case)
    case["physics"]["viscous_interaction"] = False
    # A chordwise trip replaces the surface distance; giving both is ambiguous.
    layer["trip_x_over_c"] = 0.05
    assert not validator.is_valid(case)
    del layer["trip_s_over_c"]
    validator.validate(case)
    for value in (0, 1, "0.05"):
        layer["trip_x_over_c"] = value
        assert not validator.is_valid(case)
    layer["trip_x_over_c"] = 0.05
    layer["method"] = "one_way_thwaites"
    assert not validator.is_valid(case)
    del layer["trip_x_over_c"]
    assert not validator.is_valid(case)


def test_joukowski_wall_fit_options() -> None:
    validator = jsonschema.Draft202012Validator(load_json("schemas/case.schema.json"))
    airfoil = load_json("verification/joukowski/case.json")
    for fit in ("original", "tapered", "tapered_shared_nose", "cubic_nose", "constrained_cubic_nose", "focal_nose", "focal_edges"):
        airfoil["solver"]["wall_velocity_fit"] = fit
        validator.validate(airfoil)
    airfoil["solver"]["wall_velocity_fit"] = "unknown"
    assert not validator.is_valid(airfoil)
    cylinder = load_json("verification/cylinder/case.json")
    cylinder["solver"]["wall_velocity_fit"] = "tapered"
    assert not validator.is_valid(cylinder)
    airfoil["solver"]["wall_velocity_fit"] = "focal_nose"
    airfoil["solver"]["extra_wall_velocity_fits"] = ["focal_edges", "tapered"]
    validator.validate(airfoil)
    for bad in (["unknown"], ["tapered", "tapered"]):
        airfoil["solver"]["extra_wall_velocity_fits"] = bad
        assert not validator.is_valid(airfoil)
    del cylinder["solver"]["wall_velocity_fit"]
    cylinder["solver"]["extra_wall_velocity_fits"] = ["tapered"]
    assert not validator.is_valid(cylinder)


def test_surface_wake_match_requires_both_transport_models() -> None:
    validator = jsonschema.Draft202012Validator(load_json("schemas/case.schema.json"))
    case = load_json("verification/joukowski/fixed-trip.json")
    wake = case["wake"]["displacement"] = dict(length_over_c=.5,method="energy_shear_lag",
                                               normal_speed=[0.],shear_initialization="surface_match")
    assert not validator.is_valid(case)
    case["boundary_layer"]["turbulent_model"] = "energy_shear_lag"
    validator.validate(case)
    wake["shear_initialization"] = "joined_equilibrium"
    validator.validate(case)
    wake.update(method="prescribed_shape_decay",decay_length_over_c=.05)
    assert not validator.is_valid(case)
    del wake["shear_initialization"]
    validator.validate(case)
    case["boundary_layer"]["turbulent_model"] = "bad"
    assert not validator.is_valid(case)


def test_prescribed_wake_requires_fixed_trip_and_valid_grid() -> None:
    validator = jsonschema.Draft202012Validator(load_json("schemas/case.schema.json"))
    case = load_json("verification/joukowski/fixed-trip.json")
    wake = case["wake"]["displacement"] = dict(length_over_c=.5, decay_length_over_c=.05,
                                               normal_speed=[-.01, 0, .01],y_over_c=[0.,.001,.003])
    validator.validate(case)
    for key,value in (("length_over_c",0),("decay_length_over_c",-.01),
                       ("normal_speed",[]),("normal_speed",[True]),("y_over_c",[]),("y_over_c",[".01"])):
        old = wake[key]
        wake[key] = value
        assert not validator.is_valid(case)
        wake[key] = old
    wake["method"] = "energy_shear_lag"
    assert not validator.is_valid(case)
    del wake["decay_length_over_c"]
    validator.validate(case)
    for mode in ("prescribed_shape_decay","bad"):
        wake["method"] = mode
        assert not validator.is_valid(case)
    wake["method"] = "energy_shear_lag"
    del case["boundary_layer"]
    assert not validator.is_valid(case)
    case["boundary_layer"] = {"method":"one_way_thwaites"}
    assert not validator.is_valid(case)


def test_prescribed_panel_speeds_are_airfoil_only() -> None:
    validator = jsonschema.Draft202012Validator(load_json("schemas/case.schema.json"))
    airfoil = load_json("verification/joukowski/case.json")
    airfoil["wall_normal_speed"] = [0.0]*airfoil["geometry"]["panels"]
    validator.validate(airfoil)
    cylinder = load_json("verification/cylinder/case.json")
    cylinder["wall_normal_speed"] = airfoil["wall_normal_speed"]
    assert not validator.is_valid(cylinder)
    airfoil["wall_normal_speed"] = []
    assert not validator.is_valid(airfoil)


def test_airfoil_points_need_a_truncated_far_field() -> None:
    validator = jsonschema.Draft202012Validator(load_json("schemas/case.schema.json"))
    case = load_json("verification/joukowski/fixed-trip.json")
    points = [[2-k/8, 0.01*(16-abs(16-k))] for k in range(33)] + [[2-(64-k)/8, -0.01*(k-32)*(64-k)/32] for k in range(33, 64)]
    case["geometry"] = {"kind": "airfoil_points", "center": [0, 0], "points": points, "wall_tag": "wall"}
    case["domain"]["farfield"] = "free_air"
    case["solver"].pop("wall_velocity_fit")
    validator.validate(case)
    case["domain"]["farfield"] = "analytic"
    assert not validator.is_valid(case)
    case["domain"]["farfield"] = "uniform_plus_circulation"
    validator.validate(case)
    # Displacement on the wall and along the wake (#27).
    case["wall_normal_speed"] = [0.0]*len(points)
    validator.validate(case)
    case["wake"]["displacement"] = dict(length_over_c=.5, decay_length_over_c=.05, normal_speed=[0.])
    validator.validate(case)
    case["solver"]["wall_velocity_fit"] = "focal_edges"
    validator.validate(case)
    del case["wake"]
    assert not validator.is_valid(case)
