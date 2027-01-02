import json
import math
import re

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


def test_runs_of_one_script_keep_their_order(tmp_path, monkeypatch):
    """Records of one script's tests come back by options, not by process id."""
    monkeypatch.setenv("AERO_CHECKS", str(tmp_path))
    for pid, argv in ((90, ["ladson.py", str(tmp_path), "--held-back"]), (7, ["ladson.py", "--held-back", "--shape", "finite_difference"]),
                      (500, ["ladson.py", str(tmp_path)])):
        monkeypatch.setattr("sys.argv", argv)
        monkeypatch.setattr("os.getpid", lambda pid=pid: pid)
        checks.check(" ".join(argv[1:]).replace(str(tmp_path), "exe").strip(), 1.)
    assert sorted(p.name for p in tmp_path.glob("*.jsonl")) == [
        "ladson-500.jsonl", "ladson-held-back-90.jsonl", "ladson-held-back-shape-finite_difference-7.jsonl"]
    rows, _ = verify.read_checks(tmp_path)
    assert [r["name"] for r in rows] == ["exe", "exe --held-back", "--held-back --shape finite_difference"]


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
    assert "not met, known" in text and "**FAIL**" not in text and "known not to be met: 1." in text


def test_jobs_run_ctest_in_parallel_only_when_asked(tmp_path):
    (tmp_path/"CMakeCache.txt").write_text("CMAKE_CTEST_COMMAND:INTERNAL=C:/cmake/bin/ctest.exe\n", encoding="utf-8")
    serial = verify.commands(tmp_path, tmp_path)
    assert serial["native"][0] == "C:/cmake/bin/ctest.exe" and "-j" not in serial["native"]
    assert verify.commands(tmp_path, tmp_path, 12)["native"][-2:] == ["-j", "12"]
    assert verify.commands(tmp_path, tmp_path, 12)["python"] == serial["python"]


def listed(**tests):
    return [dict(name=n.replace("_", "-"), properties=[dict(name="COST", value=float(c)), dict(name="PROCESSORS", value=p)]
                 if c else [dict(name="TIMEOUT", value=1500.)]) for n, (c, p) in tests.items()]


def test_parts_hold_every_test_once():
    tests = listed(wing_a=(900, 8), wing_b=(300, 8), wing=(980, 1), plate=(0, 1), nose=(0, 1), edge=(120, 4))
    for n in (1, 2, 4, 6):
        parts = verify.split(tests, n)
        assert len(parts) == n and all(parts)
        assert sorted(sum(parts, [])) == sorted(t["name"] for t in tests)
        assert parts == verify.split(tests[::-1], n)                 # whatever order ctest lists them in
    assert verify.split(tests, 4)[0] == ["wing-a"]                   # the longest alone


def test_part_selects_whole_names(tmp_path):
    (tmp_path/"CMakeCache.txt").write_text("CMAKE_CTEST_COMMAND:INTERNAL=ctest\n", encoding="utf-8")
    chosen = verify.commands(tmp_path, tmp_path, names=["wing", "nlf0416-cut-cells"])["native"]
    pattern = re.compile(chosen[chosen.index("-R")+1])
    assert [n for n in ("wing", "wing-a", "semispan-wing", "nlf0416-cut-cells") if pattern.search(n)] == ["wing", "nlf0416-cut-cells"]


@pytest.mark.parametrize("part", ["0/4", "5/4", "1", "1/0", "a/b", "1/4 "])
def test_wrong_part_is_refused(tmp_path, part):
    with pytest.raises(SystemExit, match="give k/n"):
        verify.part_of(tmp_path, part)


def test_compare_ignores_order_and_times(tmp_path):
    def write(name, checks, seconds):
        path = tmp_path/name
        path.write_text(json.dumps(dict(revision=name, date="2026-12-17", checks=checks,
                                        orders=[dict(script="s.py", name="o", cells=[8, 16], errors=[1., .25])],
                                        tests=[dict(suite="native", name="t", seconds=seconds, status="passed")])),
                        encoding="utf-8")
        return path
    a = dict(script="s.py", name="a", value=1., reference=None, below=None, above=None, passed=True)
    b = dict(script="t.py", name="b", value=2., reference=2., below=.1, above=None, passed=True)
    first = write("first", [a, b], 1.)
    assert verify.compare(first, write("second", [b, a], 9.)) == ([], [])
    moved = dict(b, value=2.0000000000000004)
    assert verify.compare(first, write("third", [a, moved], 1.)) == ([b], [moved])
    assert verify.compare(first, write("fourth", [a, b, b], 1.)) == ([], [b])
