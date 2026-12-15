from pathlib import Path

import numpy as np


def test_exchange_uses_integrated_flux_on_unequal_panels(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from panel_exchange import exchange

    lengths = np.array([1., 0.25, 0.5, 1.])
    result = exchange(lengths, 2, 0.125)
    np.testing.assert_allclose(result, [0., 0.125, -0.0625, 0.])
    assert lengths @ result == 0.


def test_distributed_modes_conserve_each_patch_and_share_speed_cap(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from distributed_exchange import patch_modes

    lengths = np.linspace(0.5, 1.5, 48)
    residual = np.sin(np.arange(48))
    residual[21] = -2.
    modes = patch_modes(lengths, residual, 2, 46, 0.003)
    assert modes.shape == (48, 7)
    np.testing.assert_array_equal(np.flatnonzero(modes[:,0]), [21,22])
    assert not np.any(modes[[0,1,46,47]])
    assert np.max(np.count_nonzero(modes, axis=1)) == 1
    np.testing.assert_allclose(np.max(abs(modes), axis=0), 0.003)
    np.testing.assert_allclose(lengths @ modes, 0., atol=1e-16)


def test_matching_pair_budget_only_scales_down(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from distributed_exchange import match_budget

    lengths = np.array([1., 2., 4., 8.])
    modes = np.array([[1., 0.], [-0.5, 0.], [0., 1.], [0., -0.5]])
    result = match_budget(modes, lengths, [-1., 1.])
    np.testing.assert_allclose(result, np.array([-1., 1.])/np.sqrt(5))
    np.testing.assert_allclose(lengths @ (modes@result)**2, lengths @ modes[:,0]**2)
    for small in ([0., 0.], [0., 0.25]):
        np.testing.assert_array_equal(match_budget(modes, lengths, small), small)


def test_branch_taper_preserves_signed_interior_integrals(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from branch_flux import branch_modes

    lengths = np.linspace(1., 2., 52)
    residual = np.linspace(-1., 1., 52)
    modes = branch_modes(lengths, residual, 1, 24, 50)
    assert not modes[[0, 1, 24, 50, 51]].any()
    assert not modes[:24, 1].any() and not modes[25:, 0].any()
    assert abs(modes[2, 0]) < abs(modes[10, 0])
    np.testing.assert_allclose(lengths @ modes, [lengths[2:24] @ residual[2:24],
                                               lengths[25:50] @ residual[25:50]])


def test_branch_update_rejects_new_peak_or_growing_absolute_mean(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from branch_flux import improves

    parent = dict(residual_max=1., residual_rms=0.5, mean_mismatch=-0.2)
    candidate = dict(complete_input=True, residual_max=0.9, residual_rms=0.4, mean_mismatch=0.1)
    assert improves(parent, candidate)
    assert not improves(parent, dict(candidate, residual_max=1.01))
    assert not improves(parent, dict(candidate, mean_mismatch=-0.21))
    assert not improves(parent, dict(candidate, residual_rms=0.5))
    assert not improves(parent, dict(complete_input=False))


def test_local_minimax_limits_both_signed_peaks_and_combined_speed(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from local_exchange import minimax

    # A remote negative peak limits the correction even though its wall speed is fixed.
    response = np.array([[-1.], [0.], [-1.]])
    modes = np.array([[1.], [-0.5], [0.]])
    lengths = np.array([1., 2., 3.])
    r = np.array([1., 0., -0.2])
    weight = minimax(r, response, np.zeros(3), modes, 1.)
    np.testing.assert_allclose(weight, [0.4])
    np.testing.assert_allclose(r+response@weight, [0.6, 0., -0.6])
    for sign in (-1, 1):
        smooth = sign*np.array([0.9, 0.2, 0.])
        weight = minimax(sign*r, response, smooth, modes, 1.)
        np.testing.assert_allclose(weight, [sign*0.1])
        assert max(abs(smooth+modes@weight)) <= 1.+1e-12
        assert abs(lengths @ (modes@weight)) < 1e-14


def test_local_response_includes_wall_and_replayed_bl(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    import local_exchange as local

    monkeypatch.setattr(local, "replay", lambda verify, case, vertices, fields, layer: fields)
    monkeypatch.setattr(local, "target", lambda field, edges: field**2)
    field, wall = np.array([1., 2., 3.]), np.array([0.5, 1., 2.])
    modes = np.array([[1., 0.], [-1., 1.], [0., -1.]])
    velocity = np.array([[1., 2.], [-1., 3.], [2., -1.]])
    args = (None, {"freestream":{"speed":2.}}, None, np.ones(3), {}, field, wall, modes, velocity)
    residual, response = local.local_response(*args)
    np.testing.assert_allclose(residual, (field**2-wall)/2)
    np.testing.assert_allclose(response, field[:,None]*velocity-modes/2)
    monkeypatch.setattr(local, "target", lambda field, edges: None)
    assert local.local_response(*args) is None


def test_signed_panel_transfer_and_incomplete_input(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    from endpoint_response import target

    # The upper patch stops inside panel 0 and the lower crosses panel 2.
    edges = np.array([0., 1., 1.5, 2.5, 4.])
    layer = dict(stagnation_arc=1.5,
                 upper=dict(separated=True, stations=[[0., 0., 1.], [1., 2., 0.5], [1.1, 2., None]]),
                 lower=dict(separated=True, stations=[[0., 0., 1.], [1.5, 3., 1.]]))
    np.testing.assert_allclose(target(layer, edges), [0.5, 1., 2., 2/3])
    layer["upper"]["stations"].insert(1, [0.25, 0.2, None])
    assert target(layer, edges) is None


def test_exchange_retries_discard_failed_native_prediction(monkeypatch):
    """A predicted improvement can still raise one measured residual."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    import paired_exchange as paired

    applied = {"parent": [0., 0.]}
    proposals = []

    def read(path):
        if path.name == "boundary_layer.json":
            return {}
        return {"wall_normal_speed": applied[path.stem]}

    def run(solve, out, case, vertices, name, speeds):
        proposals.append(speeds)
        applied[name] = speeds

    def state(case, source, lengths, speeds):
        residual = np.array([1., 1.])
        if source.name.endswith("-0"):
            residual = np.array([1.1, 0.1])
        elif source.name.endswith("-1"):
            residual = np.array([0.8, 0.8])
        branch = {"end_s_over_c": 0.5}
        return residual, dict(lift=0., complete_input=True, residual_max=max(residual),
                              branches={"upper": branch, "lower": branch})

    monkeypatch.setattr(paired, "read", read)
    monkeypatch.setattr(paired, "run", run)
    monkeypatch.setattr(paired, "state", state)
    monkeypatch.setattr(paired, "edge_field", lambda source: np.zeros(2))
    monkeypatch.setattr(paired, "predict", lambda *args: [
        dict(coefficients=[1., 0., 0., 0.], maximum=0.5, rms=0.4),
        dict(coefficients=[0., 1., 0., 0.], maximum=0.6, rms=0.5)])
    result = paired.refine(None, None, {}, [], np.ones(2), np.eye(2,4), None, Path("test"), "parent", steps=1)
    assert proposals == [[1., 0.], [0., 1.]]
    assert [trial["accepted"] for trial in result["trials"]] == [False, True]
    assert result["history"][-1]["source"] == "refine-01-1"
