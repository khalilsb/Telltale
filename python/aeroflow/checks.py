"""Accuracy checks that fail like an assertion and leave their numbers behind.

`aero verify` sets AERO_CHECKS to a directory. Each process then writes one
JSON line per check there. Without it, checks only pass or fail.
"""
import json
import math
import os
import re
from pathlib import Path
import sys


def _options():
    """The run's arguments other than paths, as part of a file name.

    One script may run in several tests, as ladson.py does with and without
    --held-back. Naming each file by the options, and not by the process id
    alone, keeps the report's rows in the same order however the tests are
    scheduled.
    """
    words = [a for a in sys.argv[1:] if not os.path.exists(a)]
    return "".join("-"+re.sub(r"[^\w.-]+", "_", w.lstrip("-")) for w in words)


def _record(**entry):
    folder = os.environ.get("AERO_CHECKS")
    if not folder:
        return
    script = Path(sys.argv[0]).resolve()
    entry = dict(script=f"{script.parent.name}/{script.name}", **entry)
    with (Path(folder)/f"{script.stem}{_options()}-{os.getpid()}.jsonl").open("a", encoding="utf-8") as stream:
        stream.write(json.dumps(entry)+"\n")


def check(name, value, *, reference=None, below=None, above=None, known_unmet=False):
    """Require |value - reference| < below and value > above.

    With neither limit the value is recorded as a measurement. A limit marked
    known_unmet was frozen before a study and not met; it is recorded and reported
    as such, and the caller decides whether that is still expected.
    """
    value = float(value)
    error = abs(value-float(reference or 0.))
    passed = (below is None or error < below) and (above is None or value > above)
    _record(name=name, value=value if math.isfinite(value) else None,
            reference=None if reference is None else float(reference),
            below=None if below is None else float(below), above=None if above is None else float(above),
            passed=passed, **({"known_unmet": True} if known_unmet else {}))
    if not passed and not known_unmet:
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
