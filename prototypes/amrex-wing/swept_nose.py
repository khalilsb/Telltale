"""Test the fit of the wall speed at a swept nose on a flow that is known: put the exact flow around an endless swept wing into the cells of the program's
fits, and compare the speed and the force along the chord with the exact ones.

python swept_nose.py FOLDER [64] [128]

FOLDER holds the output of the program with `nose=1` for the wings sweep-0 and sweep-20 at 64 and 128 cells. Not part of `aero verify`.
"""
import math
from pathlib import Path
import sys

import numpy as np

from nose import Pieces, Section, fit, half_thickness, mirror, root_coordinates

THICKNESS = .12
INCIDENCE = 2.6                                                 # about the lift of the middle of these wings
BANDS = (0, .01, .1, .5, .9, .97, .99, 1.01)


class Lifting(Section):
    """The section with a vortex inside it that makes the flow leave the edge smoothly."""
    CENTRE = .5

    def __init__(self, thickness, half, stream):
        super().__init__(thickness, half)
        n = -1j*self.along
        u = self.induced(self.middle)
        np.fill_diagonal(u, 0)
        a = (u*n[:, None]).real+.5*np.eye(len(n))
        own = 1j/(2*math.pi)/(self.middle-self.CENTRE)
        sources = np.linalg.solve(a, -(own*n).real)
        speed = (u*self.along[:, None]).real@sources+(own*self.along).real
        both = self.speed@np.array(stream)
        self.strength = -(both[0]+both[-1])/(speed[0]+speed[-1])
        self.total = both+self.strength*speed                   # along the wall
        self.sources = (self.sources@np.array(stream)+self.strength*sources)[:, None]*np.array([[1., 0.]])
        self.stream = stream

    def disturbance(self, z):
        """Potential without the stream, continued through the wall from outside."""
        x, inside = z.real, np.zeros(len(z), bool)
        on = (x > 0) & (x < 1)
        inside[on] = np.abs(z.imag[on]) < half_thickness(x[on], self.thickness)
        image = z.copy()
        if inside.any():
            image[inside] = mirror(z[inside], self.thickness)
        value = self.potential(image)[:, 0]-self.strength*np.angle(-(image-self.CENTRE))/(2*math.pi)
        return value+(image-z).real*self.stream[0]+(image-z).imag*self.stream[1]

    def fast(self, z):
        d = np.abs(z[:, None]-self.middle)
        k = np.clip(d.argmin(axis=1), 1, len(self.middle)-2)
        s = np.concatenate([[0], np.cumsum(np.abs(np.diff(self.middle)))])
        return np.interp(s[k]+((z-self.middle[k])*np.conj(self.along[k])).real, s, self.total)


def real_wall(at, normal, lean, h):
    """Distance along each piece's normal to the real wall."""
    def inside(far):
        p = at+far[:, None]*normal
        x = p[:, 0]-lean*p[:, 1]
        return np.where(x > 0, half_thickness(np.maximum(x, 0), THICKNESS)-np.abs(p[:, 2]), x) > 0
    out, into = np.full(len(at), -.5*h), np.full(len(at), .5*h)
    found = ~inside(out) & inside(into)
    for _ in range(40):
        middle = .5*(out+into)
        hit = inside(middle)
        out, into = np.where(hit, out, middle), np.where(hit, middle, into)
    return out, found


def study(folder, sweep, cells, say=print):
    h, lean, c, s = 1/cells, math.tan(math.radians(sweep)), math.cos(math.radians(sweep)), math.sin(math.radians(sweep))
    pieces = Pieces(folder/f"sweep-{sweep}-{cells}", h)
    x = pieces.at[:, 0]-lean*pieces.at[:, 1]
    rows = np.floor(pieces.at[:, 1]*cells).astype(int)
    first, last = int(1.*cells), int(1.*cells)+cells//2         # half a chord of the span
    keep = (rows >= first) & (rows < last) & (x < BANDS[-1])
    pieces.only(keep)
    x, area = x[keep], (pieces.normal[:, 0]*pieces.size)*h*h/((last-first)*h)
    a = math.radians(INCIDENCE)
    stream = np.array([math.cos(a), 0, math.sin(a)])
    flow = Lifting(THICKNESS/c, 700, (math.cos(a)*c, math.sin(a)))

    def across(p):                                              # in the plane across the leading edge, over its chord
        return p[..., 0]-lean*p[..., 1]+1j*p[..., 2]/c
    places = pieces.at[:, None]+h*pieces.place
    value = np.zeros(places.shape[:2])
    where, back = np.unique(np.round(across(places[pieces.used]), 9), return_inverse=True)     # the fits share their cells
    value[pieces.used] = np.concatenate([flow.disturbance(where[k:k+2000]) for k in range(0, len(where), 2000)])[back]*c
    known = np.broadcast_to(stream, (len(x), 3))
    old, _, _ = fit(pieces, value, known)
    far, found = real_wall(pieces.at, pieces.normal, lean, h)
    import copy
    real = copy.copy(pieces)
    real.at = pieces.at+far[:, None]*pieces.normal
    real.place = pieces.place-(far/h)[:, None, None]*pieces.normal[:, None]

    def focus(y):
        return .5*1.1019*THICKNESS**2+lean*np.asarray(y)+0j, np.ones(np.shape(y), complex)
    new, _, weak = fit(real, value, known, root_coordinates(real, focus))
    q = np.clip((x-.3)/.2, 0, 1)
    share = np.where(found, 1-q*q*(3-2*q), 0)[:, None]
    exact = np.sqrt(flow.fast(across(real.at))**2+(math.cos(a)*s)**2)
    cp = {"exact": 1-exact**2, "old fit": 1-(old**2).sum(axis=1), "new fit": 1-((share*new+(1-share)*old)**2).sum(axis=1)}
    # The new fit from the program's own cells, against the program: the copy here is the program's fit.
    say(f"sweep {sweep}, {cells} cells: {len(x)} pieces, {weak} planes, no real wall {(~found).sum()}")
    for name in ("old fit", "new fit"):
        off = (cp[name]-cp["exact"])*area*1e4
        bands = [off[(x >= lo if lo else x > -1) & (x < hi)].sum() for lo, hi in zip(BANDS, BANDS[1:])]
        say(f"  {name}: error of the force along the chord {off.sum():7.2f} e-4, by part of the chord", " ".join(f"{b:7.2f}" for b in bands),
            f"| speed near the nose, rms error {np.sqrt(np.mean((np.sqrt(1-cp[name])-exact)[x < .1]**2)):.4f}")
    total = (cp["exact"]*area).sum()*1e4
    say(f"  exact speed at the pieces: force along the chord {total:.2f} e-4")
    return x, cp, area


if __name__ == "__main__":
    for cells in map(int, sys.argv[2:] or (64, 128)):
        for sweep in (0, 20):
            if list(Path(sys.argv[1]).glob(f"sweep-{sweep}-{cells}-nose-*.bin")):
                study(Path(sys.argv[1]), sweep, cells)
