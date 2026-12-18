"""Run both test suites and collect their results and recorded numbers."""
from collections import Counter
from datetime import date
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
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
    # By script and options, then by process, so the order does not depend on which test ends first.
    for path in sorted(folder.glob("*.jsonl"), key=lambda p: (p.stem.rsplit("-", 1)[0], int(p.stem.rsplit("-", 1)[1]))):
        rows += [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()]
    return ([r for r in rows if "cells" not in r], [r for r in rows if "cells" in r])


# Threads numpy's BLAS and OpenMP may start in each process. MKL starts one per
# core and keeps them spinning while they wait, so tests run side by side would
# swamp the machine; with --jobs each process gets one, unless these are set.
THREADS = ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")


def commands(native_build, tmp, jobs=None):
    """The two suites' commands. With jobs, ctest runs that many tests at once."""
    native = [ctest_command(native_build), "--test-dir", native_build, "-C", "Release",
              "--output-on-failure", "--output-junit", tmp/"native.xml"]
    if jobs:
        native += ["-j", str(jobs)]
    return {"native": native,
            "python": [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", f"--junitxml={tmp/'python.xml'}"]}


def verify(native_build, out, jobs=None):
    """Write out/summary.json. Return the number of tests that did not pass.

    Serial by default. With jobs, ctest runs up to that many tests at once (each
    test's PROCESSORS counts against it), pytest runs beside ctest, its output
    printed when it ends, each process's BLAS runs on one thread, and each script's
    pool keeps to the processors its test reserves (`aeroflow.parallel`).
    """
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp/"checks").mkdir()
        env = dict(os.environ, AERO_CHECKS=str(tmp/"checks"))
        if jobs:
            env = {**{k: "1" for k in THREADS}, **env, "AERO_SHARED": "1"}
        command = commands(native_build, tmp, jobs)
        codes, start = {}, time.perf_counter()
        if jobs:
            with (tmp/"python.log").open("w", encoding="utf-8") as log:
                python = subprocess.Popen(command["python"], cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
                try:
                    codes["native"] = subprocess.run(command["native"], cwd=ROOT, env=env).returncode
                    native = time.perf_counter()-start
                finally:
                    codes["python"] = python.wait()
            print((tmp/"python.log").read_text(encoding="utf-8", errors="replace"), end="")
        else:
            codes["native"] = subprocess.run(command["native"], cwd=ROOT, env=env).returncode
            native = time.perf_counter()-start
            codes["python"] = subprocess.run(command["python"], cwd=ROOT, env=env).returncode
        wall = dict(native=round(native, 1), total=round(time.perf_counter()-start, 1))
        tests = []
        for suite in ("native", "python"):
            found = read_junit(tmp/f"{suite}.xml", suite)
            if not found or (codes[suite] and all(t["status"] == "passed" for t in found)):
                raise SystemExit(f"{suite} suite did not run to completion (exit code {codes[suite]})")
            tests += found
        checks, orders = read_checks(tmp/"checks")
    summary = dict(revision=revision(), date=date.today().isoformat(), jobs=jobs, wall_seconds=wall,
                   tests=tests, checks=checks, orders=orders)
    (out/"summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8", newline="\n")
    return sum(t["status"] != "passed" for t in tests)


def _numbers(summary):
    """Every recorded number of a summary, as a multiset of hashable rows."""
    rows = Counter()
    for key in ("checks", "orders"):
        for r in summary[key]:
            rows[tuple((k, tuple(v) if isinstance(v, list) else v) for k, v in sorted(r.items()))] += 1
    return rows


def compare(first, second):
    """The recorded numbers in which two summaries differ: (only in first, only in second).

    Checks are compared whole (value, reference, limits and result) and without
    regard to order, which depends on process ids. Test times, the date and the
    revision are ignored. Two runs of the same build must give no differences.
    """
    a, b = (_numbers(json.loads(Path(p).read_text(encoding="utf-8"))) for p in (first, second))
    return [dict(r) for r in (a-b).elements()], [dict(r) for r in (b-a).elements()]
