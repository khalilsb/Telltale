"""Run both test suites and collect their results and recorded numbers."""
from datetime import date
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

from .plotting import ROOT, revision


def ctest_command(build):
    """The ctest beside the CMake that configured this build."""
    cache = (build/"CMakeCache.txt").read_text(encoding="utf-8")
    return re.search(r"^CMAKE_CTEST_COMMAND:INTERNAL=(.*)$", cache, re.M)[1]


def read_junit(path, suite):
    tests = []
    for case in ET.parse(path).getroot().iter("testcase"):
        bad = case.find("failure") is not None or case.find("error") is not None or case.get("status") == "fail"
        skipped = case.find("skipped") is not None or case.get("status") in ("notrun", "disabled")
        tests.append(dict(suite=suite, name=case.get("name"), seconds=float(case.get("time")),
                          status="failed" if bad else "skipped" if skipped else "passed"))
    return tests


def read_checks(folder):
    rows = []
    for path in sorted(folder.glob("*.jsonl")):
        rows += [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]
    return ([r for r in rows if "cells" not in r], [r for r in rows if "cells" in r])


def verify(native_build, out):
    """Write out/summary.json. Return the number of tests that did not pass."""
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp/"checks").mkdir()
        env = dict(os.environ, AERO_CHECKS=str(tmp/"checks"))
        runs = (("native", [ctest_command(native_build), "--test-dir", native_build, "-C", "Release",
                            "--output-on-failure", "--output-junit", tmp/"native.xml"]),
                ("python", [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                            f"--junitxml={tmp/'python.xml'}"]))
        tests = []
        for suite, command in runs:
            code = subprocess.run(command, cwd=ROOT, env=env).returncode
            found = read_junit(tmp/f"{suite}.xml", suite)
            if not found or (code and all(t["status"] == "passed" for t in found)):
                raise SystemExit(f"{suite} suite did not run to completion (exit code {code})")
            tests += found
        checks, orders = read_checks(tmp/"checks")
    summary = dict(revision=revision(), date=date.today().isoformat(), tests=tests, checks=checks, orders=orders)
    (out/"summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8", newline="\n")
    return sum(t["status"] != "passed" for t in tests)
