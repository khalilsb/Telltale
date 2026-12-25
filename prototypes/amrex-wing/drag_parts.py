"""Split the error of the drag from the pressure for the section, whose exact flow is known: the flat pieces, the reading of the speed, and the solution.

python drag_parts.py FOLDER [64] [128] [256]

FOLDER holds section-<place>-<cells>.json and what goes with it, from the program with `section=1 alpha=2.6 nose=1.1`, at up to eight places in the
grid. Not part of `aero verify`.
"""
import copy
import json
import math
from pathlib import Path
import sys

import numpy as np

from nose import Pieces, fit, root_coordinates
from swept_nose import INCIDENCE, THICKNESS, Lifting, real_wall

BANDS = (0, .003, .01, .03, .1, .3, .5, .9, .97, .99, 1.01)


def focus(y):
    return .5*1.1019*THICKNESS**2+0j*np.asarray(y), np.ones(np.shape(y), complex)


def split(prefix, flow, a):
    """Errors of the force along the chord, times 1e-4: of the flat pieces, of the reading and of the solution (both by part of the chord), and the
    program's."""
    text = prefix.with_suffix(".json").read_text(encoding="utf-8")
    found = json.loads(text[text.index('{"cells'):text.rindex("}")+1])
    run, h = found["runs"][0], 1/found["cells_per_chord"]
    pieces = Pieces(prefix, h)
    pieces.only(pieces.at[:, 0] < BANDS[-1])
    x, area = pieces.at[:, 0], pieces.normal[:, 0]*pieces.size*h*1e4
    places = pieces.at[:, None]+h*pieces.place
    plane = places[..., 0]+1j*places[..., 2]
    where, back = np.unique(np.round(plane[pieces.used], 9), return_inverse=True)
    value = np.zeros(plane.shape)
    value[pieces.used] = flow.disturbance(where)[back]          # exact values in the cells of the fits
    known = np.broadcast_to([math.cos(a), 0, math.sin(a)], (len(x), 3))
    far, on = real_wall(pieces.at, pieces.normal, 0., h)
    real = copy.copy(pieces)
    real.at = pieces.at+far[:, None]*pieces.normal
    real.place = pieces.place-(far/h)[:, None, None]*pieces.normal[:, None]
    q = np.clip((x-.3)/.2, 0, 1)
    share = np.where(on, 1-q*q*(3-2*q), 0)[:, None]
    read = ((share*fit(real, value, known, root_coordinates(real, focus))[0]+(1-share)*fit(pieces, value, known)[0])**2).sum(axis=1)
    program = (pieces.found[:, :, 2]**2).sum(axis=1)
    exact = flow.fast(real.at[:, 0]+1j*real.at[:, 2])**2
    force = -2e4*flow.strength*math.sin(a)

    def by_part(e):
        return np.array([e[(x >= (lo or -1)) & (x < hi)].sum() for lo, hi in zip(BANDS, BANDS[1:])])
    along = 1e4*(run["cd_pressure"]*math.cos(a)+(run["cl_circulation"]-run["cl_pressure"])*math.sin(a))
    return ((1-exact)*area).sum()-force, by_part((exact-read)*area), by_part((read-program)*area), along


def main():
    folder, a = Path(sys.argv[1]), math.radians(INCIDENCE)
    flow = Lifting(THICKNESS, 700, (math.cos(a), math.sin(a)))
    print("parts of the chord:", *BANDS)
    for cells in map(int, sys.argv[2:] or (64, 128)):
        rows = []
        for path in sorted(folder.glob(f"section-*-{cells}.json")):
            flat, reading, solution, program = split(path.with_suffix(""), flow, a)
            rows.append([flat, reading.sum(), solution.sum(), program, *reading, *solution])
            print(f"{path.stem}: flat pieces {flat:6.2f}, reading {reading.sum():6.2f}, solution {solution.sum():6.2f}, "
                  f"together {flat+reading.sum()+solution.sum():6.2f}, the program {program:6.2f}", flush=True)
        mean, n = np.mean(rows, axis=0), len(BANDS)-1
        print(f"{cells} cells, mean of {len(rows)} places: flat pieces {mean[0]:.2f}, reading {mean[1]:.2f}, solution {mean[2]:.2f}, the program {mean[3]:.2f}")
        print("   reading, by part of the chord ", " ".join(f"{e:6.2f}" for e in mean[4:4+n]))
        print("   solution, by part of the chord", " ".join(f"{e:6.2f}" for e in mean[4+n:]))


if __name__ == "__main__":
    main()
