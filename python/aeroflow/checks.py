"""Accuracy checks that fail like an assertion and leave their numbers behind.

`aero verify` sets AERO_CHECKS to a directory. Each process then writes one
JSON line per check there. Without it, checks only pass or fail.
"""
import json
import math
import os
from pathlib import Path
import sys


def _record(**entry):
    folder = os.environ.get("AERO_CHECKS")
    if not folder:
        return
    script = Path(sys.argv[0]).resolve()
    entry = dict(script=f"{script.parent.name}/{script.name}", **entry)
    with (Path(folder)/f"{script.stem}-{os.getpid()}.jsonl").open("a", encoding="utf-8") as stream:
        stream.write(json.dumps(entry)+"\n")


def check(name, value, *, reference=None, below=None, above=None):
    """Require |value - reference| < below and value > above.

    With neither limit the value is recorded as a measurement.
    """
    value = float(value)
    error = abs(value-float(reference or 0.))
    passed = (below is None or error < below) and (above is None or value > above)
    _record(name=name, value=value if math.isfinite(value) else None,
            reference=None if reference is None else float(reference),
            below=None if below is None else float(below), above=None if above is None else float(above),
            passed=passed)
    if not passed:
        raise AssertionError(f"{name}: value {value:.6g}, reference {reference}, below {below}, above {above}")
    return value


def order(name, cells, errors, *, above=None):
    """Least-squares slope of log error against log cell size."""
    x = [-math.log(n) for n in cells]
    y = [math.log(abs(e)) for e in errors]
    mx, my = sum(x)/len(x), sum(y)/len(y)
    slope = sum((a-mx)*(b-my) for a, b in zip(x, y))/sum((a-mx)**2 for a in x)
    _record(name=name, cells=list(cells), errors=[abs(float(e)) for e in errors])
    return check(f"{name}, observed order", slope, above=above)
