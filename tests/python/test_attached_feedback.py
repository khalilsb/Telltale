import json
from pathlib import Path

import numpy as np
import pytest


def test_replay_rejects_changed_wall_state(monkeypatch,tmp_path):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from prescribed_flux import run

    (tmp_path/"step-01.json").write_text(json.dumps(dict(case_id="step-01",wall_normal_speed=[.1])))
    with pytest.raises(ValueError,match="replay diverged"):
        run(None,tmp_path/"new",{},None,"step-01",[.2],replay=tmp_path)
    assert not (tmp_path/"new").exists()


@pytest.mark.parametrize("placement",["centered","shifted"])
def test_farfield_padding_preserves_cell_faces(monkeypatch,placement):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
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
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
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
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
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
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from sensitivity import matched_drag

    profile = dict(s=[0.,.25,.5],drag=[.009,.008,.007])
    assert matched_drag(profile,.25)==.008
    with pytest.raises(ValueError):
        matched_drag(profile,.250001)


def test_anderson_solves_unstable_affine_wall_map(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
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
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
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
