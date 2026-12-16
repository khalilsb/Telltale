import json

import numpy as np
import pytest


def test_replay_rejects_changed_wall_state(monkeypatch,tmp_path):
    from aeroflow.airfoil import run

    (tmp_path/"step-01.json").write_text(json.dumps(dict(case_id="step-01",wall_normal_speed=[.1])))
    with pytest.raises(ValueError,match="replay diverged"):
        run(None,tmp_path/"new",{},None,"step-01",[.2],replay=tmp_path)
    assert not (tmp_path/"new").exists()


@pytest.mark.parametrize("placement",["centered","shifted"])
def test_farfield_padding_preserves_cell_faces(monkeypatch,placement):
    from attached_feedback import baseline, configure_grid

    def faces(padding):
        case = baseline()
        n = configure_grid(case,320,placement,padding)
        assert case["grid"]["cells"]==[n,n]
        lo,hi = (np.array(case["domain"][key]) for key in ("lower","upper"))
        spacing = (hi-lo)/n
        shift = np.array(case["grid"]["translation_fraction"])*spacing
        return np.linspace(lo,hi,n+1)-shift

    np.testing.assert_array_equal(faces(40)[40:-40],faces(0))


@pytest.mark.parametrize("field",["raw_peak","wake_peak"])
def test_tight_gate_requires_three_updates(monkeypatch,field):
    from transition_feedback import check_convergence

    history = [dict(step=i,raw_peak=1.e-7,wake_peak=1.e-7,lift=.1,endpoints=[1.,1.])
               for i in range(4)]
    data = dict(history=history,wake_intervals=32)
    history[1][field] = 2.e-6
    check_convergence(data)
    data["coupling_tolerance"] = 1.e-6
    with pytest.raises(AssertionError):
        check_convergence(data)
    history[1][field] = 1.e-6
    check_convergence(data)


def test_wake_path_needs_three_consecutive_passes(monkeypatch):
    from transition_feedback import check_convergence

    history = [dict(step=i,raw_peak=0.,wake_peak=0.,path_peak=1.e-6,lift=.1,endpoints=[1.,1.])
               for i in range(4)]
    data = dict(history=history,wake_intervals=16,path_tolerance=1.e-6)
    history[1]["path_peak"] = 1.1e-6
    with pytest.raises(AssertionError):
        check_convergence(data)
    history[1]["path_peak"] = 1.e-6
    check_convergence(data)


def test_wake_drag_requires_shared_station(monkeypatch):
    from sensitivity import matched_drag

    profile = dict(s=[0.,.25,.5],drag=[.009,.008,.007])
    assert matched_drag(profile,.25)==.008
    with pytest.raises(ValueError):
        matched_drag(profile,.250001)


def test_anderson_solves_unstable_affine_wall_map(monkeypatch):
    from attached_feedback import mix

    # A single unstable mode plus a second mode with a different decay rate.
    fixed = np.array([.2,-.3])
    applied = np.zeros(2)
    memory = []
    for _ in range(3):
        defect = np.array([-6.,-1.])*(applied-fixed)
        applied = mix(applied,defect,.5,memory,2)
    np.testing.assert_allclose(applied,fixed,atol=1e-13,rtol=0)
    np.testing.assert_allclose(mix(applied,np.zeros(2),.5,memory,2),fixed)
    assert len(memory)==3


def test_plain_and_repeated_wall_updates(monkeypatch):
    from attached_feedback import mix

    x = np.array([2.,3.])
    residual = np.array([-.5,.5])
    memory = []
    np.testing.assert_array_equal(mix(x,residual,.5,memory,0),x+.5*residual)
    assert not memory
    for _ in range(4):
        trial = mix(x,residual,.5,memory,1)
        np.testing.assert_array_equal(trial,x+.5*residual)
        x = trial
    assert len(memory)==2


def test_stop_messages_name_reason_and_place():
    from attached_feedback import describe

    history = [dict(step=0,raw_peak=.1,wake_peak=.2),
               dict(step=1,raw_peak=3.e-3,wake_peak=4.e-4,delta_lift=2.e-3)]
    base = dict(history=history,coupling_tolerance=1.e-4)
    assert describe(dict(base,status="criteria_met"))=="converged after 1 updates"
    stuck = describe(dict(base,status="iteration_limit"))
    assert stuck.startswith("no convergence in 1 updates (limit 1e-04)")
    assert "wall residual 3.0e-03" in stuck and "lift change 2.0e-03" in stuck
    failure = dict(code="boundary_layer",message="upper side, 0.034 chords from stagnation: "
                   "laminar separation before or at trip")
    stopped = describe(dict(base,status="layer_failure",failed_step=0,failure=failure))
    assert stopped=="stopped in the one-way solve, boundary layer: "+failure["message"]
    outer = describe(dict(base,status="outer_failure",failed_step=3,
                          failure=dict(code="outer_solve",message="basis or combined flow above tolerance")))
    assert outer.startswith("stopped at update 3, outer solve:")


def test_starting_fit_is_replaced_before_convergence_counts(monkeypatch, tmp_path):
    """The first solves use the smoother fit, and none of them counts towards convergence."""
    import attached_feedback as feedback

    used = []

    def solve(exe, out, case, vertices, name, applied, replay=None):
        used.append(case["solver"]["wall_velocity_fit"])
        folder = out/name
        folder.mkdir()
        side = dict(end_s=1., trip_s_over_c=.1)
        (folder/"boundary_layer.json").write_text(json.dumps(dict(upper=side, lower=side, stagnation_contour_arc=1.)))
        return dict(wall=0., lift=.1, drag_wake_momentum=.01, outer_residual=0.), None
    monkeypatch.setattr(feedback, "run", solve)
    monkeypatch.setattr(feedback, "wall_targets", lambda verify, case, folder, lengths, width: (0*lengths, 0*lengths))
    report = feedback.chain(None, None, tmp_path, 20, "centered", 0., 12, wall_fit="focal_nose",
                            start_fit="tapered_shared_nose", start_steps=3)
    assert report["status"] == "criteria_met"
    assert used[:3] == ["tapered_shared_nose"]*3 and set(used[3:]) == {"focal_nose"}
    assert len(used) == 3+1+3      # the switch itself does not count, then three passes
