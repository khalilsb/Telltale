"""The panel methods with wall blowing and wake sources, against exact flows (#75)."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from aeroflow.coordinates import naca4
from aeroflow.panel import Panels

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"verification/airfoil"))
from edge_sources import ALPHA, CHORD, INTERVALS, SECTIONS, WAKE, Displaced, layers  # noqa: E402
from karman_trefftz import Section  # noqa: E402

DEGREES = math.degrees(ALPHA)


def compiled(points, length, intervals, loads):
    """`aero-verify --displaced-section`: the C++ section of the wing's strips."""
    solve = Path(os.environ.get("AERO_SOLVE", ROOT/"build/msvc/Release/aero-solve.exe"))
    exe = solve.with_name(solve.name.replace("aero-solve", "aero-verify"))
    if not exe.exists():
        pytest.skip(f"aero-verify not built at {exe}")
    item = dict(points=np.asarray(points).tolist(), wake_length=length, wake_intervals=intervals,
                loads=[dict(alpha=a, wall=list(map(float, wall)), wake=list(map(float, wake))) for a, wall, wake in loads])
    done = subprocess.run([exe, "--displaced-section"], input=json.dumps(item), capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def pieces(panels, length, strengths):
    """The straight wake of the C++ section: equal intervals along the bisector of the trailing edge."""
    ends = panels.z[0]-panels.bisector*length*np.arange(len(strengths)+1)/len(strengths)
    return list(zip(ends[:-1], ends[1:], strengths))


def exact_wake_speed(body, wall, wake, height, point):
    """u - iv of the exact flow at a point of the plane, from the circle plane of `Displaced`."""
    sec = body.section
    q, image, m = body.sources(wall, wake, height)
    circulation, _ = body.flow(wall, wake, height)
    w = body.inverse(np.array([point]))[0]-sec.c
    rate = sec.k*(np.exp(-1j*ALPHA)-sec.radius**2*np.exp(1j*ALPHA)/w**2)+1j*circulation/(2*math.pi*w)
    rate += np.sum(m/(2*math.pi)*(1/(w-q)+1/(w-image)-1/w))
    step = 1e-5
    slope = (sec.k*(sec.raw(w+sec.c+step)-sec.raw(w+sec.c-step)))/(2*step)
    return rate/slope


@pytest.mark.parametrize("name", SECTIONS)
def test_blowing_and_a_straight_wake_against_the_exact_flow(name):
    """Tail panels of 0.4% of a side, as the coupled runs use: lift within 0.1%."""
    # turned: the exact wake leaves along the bisector of the walls, as the panel method's does.
    body = Displaced(Section(*SECTIONS[name]), 256, turned=True)
    panels = Panels(np.column_stack((body.points.real, body.points.imag)))
    wall, wake, height = layers(body)["wall and wake"]
    plain, _ = body.flow(0*wall, [], [])
    circulation, speed = body.flow(wall, wake, height)
    assert abs(circulation/plain-1) > .01             # the sources matter
    parts = pieces(panels, WAKE*CHORD, wake)
    gamma, found = panels.solve(DEGREES, wall=wall, wake=parts)
    assert found == pytest.approx(circulation, rel=1e-3)
    ahead = body.distance > .02
    assert np.abs(-(gamma[:-1]+gamma[1:])/2-speed)[ahead].max() < 3e-3
    # Along the wake, clear of the sources' own intervals: halfway along and at its end.
    for point in (parts[INTERVALS//2][0]+.1j*CHORD, parts[-1][1]+.1*CHORD):
        assert abs(panels.velocity(point, gamma, DEGREES, wall=wall, wake=parts)
                   - exact_wake_speed(body, wall, wake, height, point)) < 1e-3


def test_the_error_falls_with_the_tail_panels():
    """Shorter panels at the edge, down to 1e-5 chords, cut the error in lift from 7.5e-4 to 1e-4."""
    section = Section(*SECTIONS["16° edge"])
    body = Displaced(section, 1024)
    panels = Panels(np.column_stack((body.points.real, body.points.imag)))
    wall, wake, height = layers(body)["wall and wake"]
    circulation, _ = body.flow(wall, wake, height)
    found = panels.solve(DEGREES, wall=wall, wake=pieces(panels, WAKE*CHORD, wake))[1]
    assert found == pytest.approx(circulation, rel=1.5e-4)


def test_no_sources_is_the_plain_section():
    panels = Panels(naca4("3412", 60)[:-1])
    plain, sourced = panels.solve(4.), panels.solve(4., wall=np.zeros(120), wake=pieces(panels, .5, np.zeros(5)))
    np.testing.assert_array_equal(plain[0], sourced[0])


@pytest.mark.parametrize("code", ["0012", "3412"])
def test_the_compiled_section_matches_the_independent_one(code):
    points = naca4(code, 80)[:-1]
    panels, n, m = Panels(points), 160, 16
    rng = np.random.default_rng(75)
    loads = [(3., np.zeros(n), np.zeros(m)), (-2., .05*rng.random(n), np.zeros(m)),
             (5., .05*rng.random(n), -.04*rng.random(m))]
    for (alpha, wall, wake), got in zip(loads, compiled(points, .5, m, loads)):
        parts = pieces(panels, .5, wake)
        gamma, circulation = panels.solve(alpha, wall=wall, wake=parts)
        np.testing.assert_allclose(got["wall"], gamma, atol=1e-10)
        assert got["lift"] == pytest.approx(2*circulation, abs=1e-10)
        middles = [(a+b)/2 for a, b, _ in parts]
        along = [(panels.velocity(p, gamma, alpha, wall=wall, wake=parts)*-panels.bisector).real for p in middles]
        np.testing.assert_allclose(got["wake"], along, atol=1e-10)
