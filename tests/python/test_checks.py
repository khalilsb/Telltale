import json
import math

import pytest

from aeroflow import checks, report, verify


def test_checks_record_values_and_still_fail(tmp_path, monkeypatch):
    monkeypatch.setenv("AERO_CHECKS", str(tmp_path))
    checks.check("close", 1.01, reference=1, below=.1)
    checks.check("measured only", 5.)
    assert checks.order("second", (8, 16, 32), (4., 1., .25), above=1.9) == pytest.approx(2)
    with pytest.raises(AssertionError, match="far"):
        checks.check("far", 2., reference=1, below=.1)
    with pytest.raises(AssertionError):
        checks.check("nan", math.nan, below=1)
    with pytest.raises(AssertionError):
        checks.check("low", 1., above=1)
    checks.check("known", 2., below=1, known_unmet=True)     # recorded, does not raise
    rows, orders = verify.read_checks(tmp_path)
    assert [r["passed"] for r in rows] == [True, True, True, False, False, False, False]
    assert rows[-1]["known_unmet"] and "known_unmet" not in rows[0]
    assert rows[4]["value"] is None
    assert orders[0]["cells"] == [8, 16, 32]


def test_checks_need_no_directory(monkeypatch):
    monkeypatch.delenv("AERO_CHECKS", raising=False)
    with pytest.raises(AssertionError):
        checks.check("far", 2., below=1)


def test_junit_status(tmp_path):
    path = tmp_path/"j.xml"
    path.write_text('<testsuite><testcase name="a" time="1" status="run"/>'
                    '<testcase name="b" time="1" status="fail"><failure/></testcase>'
                    '<testcase name="c" time="0"><skipped/></testcase></testsuite>')
    assert [t["status"] for t in verify.read_junit(path, "native")] == ["passed", "failed", "skipped"]


def test_report_shows_failures(tmp_path):
    row = dict(script="cylinder/sweep.py", name="q", value=2., reference=1., below=.1, above=None, passed=False)
    summary = dict(revision="r", date="d", checks=[row], orders=[],
                   tests=[dict(suite="native", name="t", seconds=1., status="failed")])
    report.write(json.loads(json.dumps(summary)), tmp_path/"page.md", tmp_path)
    text = (tmp_path/"page.md").read_text(encoding="utf-8")
    assert "**FAIL**" in text and "native `t`: failed" in text and "| CTest | 0 | 1 |" in text


def test_report_marks_known_unmet_limits(tmp_path):
    row = dict(script="joukowski/transition_prediction.py", name="q", value=.13, reference=None, below=.1,
               above=None, passed=False, known_unmet=True)
    summary = dict(revision="r", date="d", checks=[row], orders=[],
                   tests=[dict(suite="native", name="t", seconds=1., status="passed")])
    report.write(json.loads(json.dumps(summary)), tmp_path/"page.md", tmp_path)
    text = (tmp_path/"page.md").read_text(encoding="utf-8")
    assert "not met, known" in text and "**FAIL**" not in text and "1 of the limits not passed" in text
