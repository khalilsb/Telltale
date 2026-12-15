import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pytest


@pytest.fixture
def scratch():
    with TemporaryDirectory() as directory:
        yield Path(directory)


@pytest.mark.parametrize("case_type,expected", [
    ("reject_all", "stalled_no_valid_step"),
    ("floor_only", "stalled_at_weight_floor"),
    ("small_complete", "converged"),
    ("worse_max", "stalled_no_residual_decrease"),
    ("better_rms", "iteration_limit"),
])
def test_retry_from_accepted_state(scratch, monkeypatch, case_type, expected):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    import adaptive_relaxation as adaptive

    baseline = scratch/"unforced"
    baseline.mkdir()
    baseline.with_suffix(".json").write_text(json.dumps({"domain": {"upper": [1], "lower": [0]}, "grid": {"cells": [2]}}))
    (baseline/"result.json").write_text('{"status":"converged","coefficients":{},"convergence":{}}')
    (baseline/"diagnostics.json").write_text('{"wall_mass_flux":0}')
    monkeypatch.setattr(adaptive, "polygon", lambda case: [0, 1, 2])
    monkeypatch.setattr(adaptive, "update", lambda verify, src, lengths, raw, width: raw.copy())
    monkeypatch.setattr(adaptive, "MAX_HALVINGS", 1)
    proposals = []

    def run(solve, output, case, vertices, name, speeds):
        proposals.append(speeds[0])
        return {}, []

    def evaluate(case, src, lengths, applied, flow):
        complete = src == baseline or case_type in ("small_complete", "worse_max", "better_rms") or (
            case_type == "floor_only" and src.name.endswith("try-1"))
        residual = 1e-6 if case_type == "small_complete" else 1.
        rms = residual
        if case_type in ("worse_max", "better_rms"):
            residual = 1. + applied[0]
            rms = 0.5*np.exp(-applied[0])
        branch = {"end_s_over_c": 0.5}
        return applied + (residual if complete else 1000.), dict(lift=0., branches={"upper":branch, "lower":branch},
            complete_input=complete, residual_max=residual if complete else None, residual_rms=rms if complete else None)

    monkeypatch.setattr(adaptive, "run", run)
    monkeypatch.setattr(adaptive, "evaluate", evaluate)
    out = scratch/"run"
    rule = {"worse_max": "maximum", "better_rms": "rms", "small_complete": "maximum"}.get(case_type, "coverage")
    adaptive.chain(None, None, baseline, out, 6, rule)
    data = adaptive.read(out/"history.json")
    assert data["status"] == expected
    if case_type == "floor_only":
        np.testing.assert_allclose(proposals, [0.25, 0.125, 0.375, 0.25, 0.5, 0.375])
        assert [t["parent"] for t in data["trials"]][::2] == ["unforced", "step-01-try-1", "step-02-try-1"]
    elif case_type == "reject_all":
        assert len(data["history"]) == 1
        assert proposals == [0.25, 0.125]
    elif case_type == "worse_max":
        assert len(data["history"]) == 1
        assert all(t["rejection_reason"] == "no_residual_decrease" for t in data["trials"])
        assert proposals == [0.25, 0.125]
    elif case_type == "better_rms":
        assert len(data["history"]) == 7
        assert all(t["accepted"] for t in data["trials"])
    else:
        assert len(data["history"]) == 4
