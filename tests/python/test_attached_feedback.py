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


def test_start_from_a_saved_run_keeps_the_flow_through_the_wall(tmp_path):
    from attached_feedback import baseline, polygon, saved_speeds

    case = baseline()
    case["geometry"]["panels"] = 64
    lengths = abs(np.diff(polygon(case)))
    case["wall_normal_speed"] = list(np.linspace(-.01, .03, 64))
    case["wake"]["displacement"] = dict(length_over_c=.5, normal_speed=[.04, .02, .01, 0.])
    (tmp_path/"step-01.json").write_text(json.dumps(case))
    history = dict(status="criteria_met", history=[{}, {}])
    (tmp_path/"history.json").write_text(json.dumps(history))
    same, wake = saved_speeds(tmp_path, lengths, 4, .5)
    np.testing.assert_allclose(same, case["wall_normal_speed"], rtol=0, atol=1e-12)
    np.testing.assert_allclose(wake, [.04, .02, .01, 0.], atol=1e-15)
    halves = np.repeat(lengths/2, 2)
    fine, wake = saved_speeds(tmp_path, halves, 2, .5)
    np.testing.assert_allclose(fine, np.repeat(case["wall_normal_speed"], 2), rtol=0, atol=1e-12)
    np.testing.assert_allclose(wake, [.03, .005], atol=1e-15)
    with pytest.raises(ValueError, match="length of 0.25 chords"):
        saved_speeds(tmp_path, lengths, 4, .25)
    (tmp_path/"history.json").write_text(json.dumps(dict(history, status="iteration_limit")))
    with pytest.raises(ValueError, match="did not converge"):
        saved_speeds(tmp_path, lengths, 4, .5)


def test_smaller_steps_follow_the_switch_of_fits(monkeypatch, tmp_path):
    """The four updates after the starting fit gives way use a quarter, the others a half."""
    import attached_feedback as feedback

    weights = []

    def solve(exe, out, case, vertices, name, applied, replay=None):
        folder = out/name
        folder.mkdir()
        side = dict(end_s=1., trip_s_over_c=.1)
        (folder/"boundary_layer.json").write_text(json.dumps(dict(upper=side, lower=side, stagnation_contour_arc=1.)))
        return dict(wall=0., lift=.1, drag_wake_momentum=.01, outer_residual=0.), None
    monkeypatch.setattr(feedback, "run", solve)
    # A residual that never settles, so every step mixes.
    monkeypatch.setattr(feedback, "wall_targets", lambda verify, case, folder, lengths, width: (0*lengths+1, 0*lengths+1))
    monkeypatch.setattr(feedback, "mix", lambda applied, defect, weight, memory, depth: weights.append(weight) or applied)
    report = feedback.chain(None, None, tmp_path, 20, "centered", 0., 10, wall_fit="focal_nose",
                            start_fit="tapered_shared_nose", start_steps=3)
    assert report["status"] == "iteration_limit" and report["switch_weight"] == .25
    assert weights == [.5]*3+[.25]*4+[.5]*4      # one solve more than updates, each followed by a mix
    weights.clear()
    (tmp_path/"plain").mkdir()
    feedback.chain(None, None, tmp_path/"plain", 20, "centered", 0., 6, wall_fit="focal_nose")
    assert weights == [.5]*7
