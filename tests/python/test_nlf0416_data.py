"""The NLF(1)-0416 data of TP-1861: coordinates, orifices, symbols and brackets."""
import csv
from pathlib import Path

import numpy as np
import pytest

from aeroflow.coordinates import read

DATA = Path(__file__).resolve().parents[2]/"verification/airfoil/experiment"
REYNOLDS = {"9a": 1e6, "9b": 2e6, "9c": 3e6, "9d": 4e6}


def rows(name):
    with open(DATA/name, encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


@pytest.fixture(scope="module")
def orifices():
    out = {"upper": [], "lower": []}
    for r in rows("nlf0416_orifices.csv"):
        out[r["surface"]].append(float(r["x_over_c"]))
    return out


def test_orifices_follow_table_two(orifices):
    assert len(orifices["upper"]) == 30 and len(orifices["lower"]) == 29
    for xs in orifices.values():
        assert np.all(np.diff(xs) > 0) and 0 < xs[0] and xs[-1] < 1
    # The two values the NTRS text layer garbles.
    assert .049943 in orifices["upper"]
    z = {float(r["x_over_c"]): float(r["z_over_c"]) for r in rows("nlf0416_orifices.csv") if r["surface"] == "upper"}
    assert z[.551373] == .084104


def test_coordinates_are_table_one():
    pts = read(DATA/"nlf0416.dat")
    assert len(pts) == 62                       # 33 + 30 points, the nose shared
    assert np.allclose(pts[0], (1, 0)) and np.allclose(pts[-1], (1, 0)) and np.allclose(pts[32], (0, 0))
    assert np.allclose(pts[1], (.99656, .00098)) and np.allclose(pts[-2], (.99633, .00065))


def test_symbols_sit_at_orifices_of_their_surface(orifices):
    symbols = rows("nlf0416_fig9_symbols.csv")
    assert {s["figure"] for s in symbols} == set(REYNOLDS)
    for s in symbols:
        assert float(s["x_over_c"]) in orifices[s["surface"]]
        assert s["fill"] in ("open", "solid") and s["reading"] in ("both", "one") and s["overlap"] in ("yes", "no")


def test_brackets_are_adjacent_orifices(orifices):
    brackets = rows("nlf0416_transition.csv")
    assert len(brackets) == 140
    for b in brackets:
        holes = orifices[b["surface"]]
        k = holes.index(float(b["x_last_laminar"]))
        assert holes[k+1] == float(b["x_first_turbulent"])
        assert float(b["reynolds"]) == REYNOLDS[b["figure"]]
        assert b["reading"] in ("firm", "uncertain")
        assert -1.2 <= float(b["cl"]) <= 1.8


def test_split_covers_every_bracket_once():
    brackets = rows("nlf0416_transition.csv")
    for b in brackets:
        expected = "development" if float(b["reynolds"]) in (2e6, 4e6) else "held_back"
        assert b["set"] == expected
    keys = [(b["figure"], b["surface"], b["cl"]) for b in brackets]
    assert len(keys) == len(set(keys))
    counts = {s: sum(b["set"] == s for b in brackets) for s in ("development", "held_back")}
    assert counts == {"development": 78, "held_back": 62}


def test_uncertain_brackets_are_the_six_described():
    brackets = rows("nlf0416_transition.csv")
    uncertain = sorted((b["figure"], b["surface"], b["cl"]) for b in brackets if b["reading"] == "uncertain")
    assert uncertain == [("9a", "lower", "0.200"), ("9a", "upper", "0.200"), ("9b", "lower", "-0.385"),
                         ("9b", "lower", "-0.491"), ("9b", "upper", "1.617"), ("9c", "upper", "0.319")]
    firm = {f: sum(b["figure"] == f and b["reading"] == "firm" for b in brackets) for f in REYNOLDS}
    assert firm == {"9a": 34, "9b": 44, "9c": 25, "9d": 31}
    symbols = rows("nlf0416_fig9_symbols.csv")
    assert sum(s["reading"] == "both" for s in symbols) == 274
    assert sorted((s["figure"], s["surface"], s["fill"]) for s in symbols if s["reading"] == "one") == [
        ("9a", "lower", "open"), ("9a", "lower", "solid"), ("9a", "upper", "solid"), ("9b", "upper", "open")]
