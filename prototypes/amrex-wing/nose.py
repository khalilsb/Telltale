"""Find the cause of the wrong pressure at the nose: repeat the program's fit of the wall speed outside it, with exact values and with other coordinates.

python nose.py EXE [--processes 6] [--out FOLDER] [--saved]

EXE is the MPI build of README.md. `--saved` scores the output that is already in FOLDER. The limits are in
verification/wing/nose-pressure-limits.md. Not part of `aero verify`.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT/"python"), str(HERE)]
from aeroflow.flow import read_wing  # noqa: E402
from aeroflow.surface_mesh import prepare, read_stl, wing_mesh, write_stl, write_wing  # noqa: E402
from measure import solve  # noqa: E402

FRONT = .1                                                      # part of the chord that is scored
CELLS = (64, 128)
SECTIONS = (.12, .18)
TERMS = 10
STREAMS = ("along x", "along z")
SHAPE = dict(sweep=3., twist=-3., dihedral=3., taper=.5, thinning=.13/.18)


def half_thickness(x, t):
    return 5*t*(.2969*np.sqrt(x)+x*(-.126+x*(-.3516+x*(.2843-.1036*x))))


# ---- The program's output

class Pieces:
    """Pieces of wall near the nose with the cells of their fits, one row a piece. Lengths in chords, places of cells in cells."""
    def __init__(self, prefix, h):
        rows = []
        for path in sorted(prefix.parent.glob(prefix.name+"-nose-*.bin")):
            data, at = np.fromfile(path), 0
            while at < len(data):
                m = int(data[at+7])
                rows.append((data[at:at+26], data[at+26:at+26+6*m].reshape(m, 6)))
                at += 26+6*m
        head = np.array([r[0] for r in rows])
        most = max(len(r[1]) for r in rows)
        cells = np.zeros((len(rows), most, 6))
        self.used = np.zeros((len(rows), most), bool)
        for k, (_, c) in enumerate(rows):
            cells[k, :len(c)], self.used[k, :len(c)] = c, True
        self.h, self.at, area, self.good = h, head[:, :3], head[:, 3:6], head[:, 6] == 1
        self.size = np.linalg.norm(area, axis=1)
        self.normal = area/self.size[:, None]                   # into the wing
        self.known, self.found = head[:, 8:17].reshape(-1, 3, 3), head[:, 17:26].reshape(-1, 3, 3)      # piece, direction, flow
        self.place, self.value = cells[..., :3], cells[..., 3:]  # value: piece, cell, flow

    def only(self, keep):
        for name in ("used", "at", "good", "size", "normal", "known", "found", "place", "value"):
            setattr(self, name, getattr(self, name)[keep])
        return self


def at_the_wall(pieces, thickness):
    """The same pieces with the place and the normal of the nearest point of the real section."""
    import copy
    z = pieces.at[:, 0]+1j*pieces.at[:, 2]
    side = np.where(z.imag > 0, 1, -1)
    c = 5*thickness*np.array([.2969, -.126, 0, -.3516, 0, .2843, 0, -.1036])
    k = np.arange(1, 9)
    s = np.sqrt(np.linspace(0, .15, 4001))                      # places along one side, as in `mirror`
    line = s*s+1j*(c*s[:, None]**k).sum(axis=1)
    s = s[np.abs(z.real[:, None]+1j*np.abs(z.imag[:, None])-line).argmin(axis=1)]
    for _ in range(3):                                          # and closer, along the slope
        slope = 2*s+1j*(c*k*s[:, None]**(k-1)).sum(axis=1)
        s = np.maximum(s+((z.real+1j*np.abs(z.imag)-s*s-1j*(c*s[:, None]**k).sum(axis=1))*np.conj(slope)).real/np.abs(slope)**2, 0)
    slope = 2*s+1j*side*(c*k*s[:, None]**(k-1)).sum(axis=1)
    here = s*s+1j*side*(c*s[:, None]**k).sum(axis=1)
    normal = -1j*side*slope/np.abs(slope)                       # into the wing
    out = copy.copy(pieces)
    out.place = pieces.place.copy()
    out.place[..., 0] += ((z-here).real/pieces.h)[:, None]
    out.place[..., 2] += ((z-here).imag/pieces.h)[:, None]
    out.at = np.column_stack([here.real, pieces.at[:, 1], here.imag])
    out.normal = np.column_stack([normal.real, np.zeros(len(z)), normal.imag])
    if ((out.normal*pieces.normal).sum(axis=1) < .5).any():
        raise RuntimeError("a normal turned round")
    return out


def fit(pieces, value, known, coordinates=None):
    """Velocity on the wall from `value`, r in the cells (piece, cell), as the program finds it: the quadratic through the cells and the slope
    of r across the wall. `coordinates` gives those of the cells and, at the piece, their slopes over the place in cells."""
    d = pieces.place
    a, slopes = (d, np.broadcast_to(np.eye(3), (len(d), 3, 3))) if coordinates is None else coordinates
    b = np.stack([np.ones(a.shape[:2]), *(a[..., k] for k in range(3)), *(a[..., k]**2 for k in range(3)),
                  a[..., 0]*a[..., 1], a[..., 0]*a[..., 2], a[..., 1]*a[..., 2]], axis=2)
    weight = pieces.used/(1+(d**2).sum(axis=2))
    across = np.einsum("pkl,pl->pk", slopes, pieces.normal)      # slope along the normal of each coordinate
    wanted = -np.einsum("pd,pd->p", known, pieces.normal)*pieces.h

    def solve_for(terms, which):
        m = np.einsum("pc,pca,pce->pae", weight[which], b[which][..., :terms], b[which][..., :terms])
        m[:, 1:4, 1:4] += 100*across[which][:, :, None]*across[which][:, None, :]
        inverse = np.linalg.inv(m)
        rows = np.einsum("pkl,pka,pca,pc->plc", slopes[which], inverse[:, 1:4], b[which][..., :terms], weight[which])
        right = 100*np.einsum("pkl,pke,pe->pl", slopes[which], inverse[:, 1:4, 1:4], across[which])*wanted[which][:, None]
        return np.einsum("plc,pc->pl", rows, value[which])+right, np.abs(rows).sum(axis=2).max(axis=1)
    out, size = np.empty((len(d), 3)), np.full(len(d), np.inf)
    enough = np.flatnonzero(pieces.used.sum(axis=1) >= 14)
    out[enough], size[enough] = solve_for(TERMS, enough)
    weak = np.flatnonzero(~(size < 10))
    if len(weak):
        out[weak], size[weak] = solve_for(4, weak)
    return known+out/pieces.h, size < 10, len(weak)


def root_coordinates(pieces, focus):
    """Coordinates in which a round nose is flat: the square root of the distance from its focus, scaled to cells at the piece.

    `focus(y)` gives the place (x, z) of the focus and the direction into the wing, both as complex numbers."""
    h, p = pieces.h, pieces.at
    y = p[:, None, 1]+h*pieces.place[..., 1]
    z = p[:, None, 0]+h*pieces.place[..., 0]+1j*(p[:, None, 2]+h*pieces.place[..., 2])
    f, e = focus(y)
    f0, e0 = focus(p[:, 1])
    here = p[:, 0]+1j*p[:, 2]
    root = np.sqrt(-(here-f0)/(e0*h))
    tangent = 1j*(pieces.normal[:, 0]+1j*pieces.normal[:, 2])
    tangent /= np.abs(tangent)
    turn = h*(-1/(2*root*e0*h))*tangent                         # slope of the root along the wall, per cell
    s = (np.sqrt(-(z-f)/(e*h))-root[:, None])/turn[:, None]
    away = 1e-5*h                                               # the focus moves with y, so s has a slope along y too
    fa, ea = focus(p[:, 1]+away)
    fb, eb = focus(p[:, 1]-away)
    along = (np.sqrt(-(here-fa)/(ea*h))-np.sqrt(-(here-fb)/(eb*h)))/turn*h/(2*away)
    slopes = np.zeros((len(p), 3, 3))
    one = np.conj(tangent)                                      # ds/dz at the piece, per cell
    slopes[:, 0] = np.column_stack([one.real, along.real, -one.imag])
    slopes[:, 1] = np.column_stack([one.imag, along.imag, one.real])
    slopes[:, 2, 1] = 1
    return np.stack([s.real, s.imag, pieces.place[..., 1]], axis=2), slopes


# ---- The exact flow without circulation, from sources on a polygon

def mirror(z, thickness):
    """Mirror images in the wall, of points above the chord line in the upper side and of others in the lower side."""
    side = np.where(z.imag > 0, 1, -1)
    c = 5*thickness*np.array([.2969, -.126, 0, -.3516, 0, .2843, 0, -.1036])     # of s, s^2, ... with s the root of x
    powers = np.arange(1, 9)
    s = np.sqrt(np.maximum(z.real, 1e-6)).astype(complex)
    for _ in range(60):
        step = (s*s+1j*side*(c*s[:, None]**powers).sum(axis=1)-z)/(2*s+1j*side*(c*powers*s[:, None]**(powers-1)).sum(axis=1))
        s -= step
    if np.abs(step).max() > 1e-10:
        raise RuntimeError("no mirror image")
    s = np.conj(s)
    return s*s+1j*side*(c*s[:, None]**powers).sum(axis=1)


class Section:
    def __init__(self, thickness, half):
        self.thickness = thickness
        x = .5*(1-np.cos(np.linspace(0, math.pi, half+1)))
        t = half_thickness(x, thickness)
        t[0] = t[-1] = 0
        z = np.concatenate([(x+1j*t)[::-1], (x-1j*t)[1:]])      # tail, upper side, nose, lower side, tail
        self.start, edge = z[:-1], np.diff(z)
        self.length = np.abs(edge)
        self.along = edge/self.length
        self.middle = self.start+edge/2
        n = -1j*self.along                                      # out of the wing: right of the way around, which runs counter-clockwise
        u = self.induced(self.middle)
        np.fill_diagonal(u, 0)                                  # its own part is added below, on the outer side
        a = (u*n[:, None]).real+.5*np.eye(len(n))
        self.sources = np.linalg.solve(a, np.column_stack([-n.real, -n.imag]))
        tangent = (u*self.along[:, None]).real@self.sources+np.column_stack([self.along.real, self.along.imag])
        self.speed = tangent                                    # along the wall, for the streams along x and z

    def induced(self, z):
        """u - iw at z from unit sources on each piece."""
        q = (z[:, None]-self.start)/self.along
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.log(q/(q-self.length))/(2*math.pi)/self.along

    def potential(self, z):
        """Of the disturbance, for both streams."""
        out = np.empty((len(z), 2))
        for k in range(0, len(z), 500):
            q = (z[k:k+500, None]-self.start)/self.along
            part = q*np.log(q)-(q-self.length)*np.log(q-self.length)-self.length
            out[k:k+500] = part.real/(2*math.pi)@self.sources
        return out

    def outer(self, z):
        """The same at any point, continued through the wall from outside: at a point inside, the whole potential is that of its mirror image."""
        x, inside = z.real, np.zeros(len(z), bool)
        on = (x > 0) & (x < 1)
        inside[on] = np.abs(z.imag[on]) < half_thickness(x[on], self.thickness)
        image = z.copy()
        image[inside] = mirror(z[inside], self.thickness)
        return self.potential(image)+np.column_stack([image.real-z.real, image.imag-z.imag]), inside

    def wall(self, z):
        """Speed on the wall at the places nearest to z."""
        d = np.abs(z[:, None]-self.middle)
        k = np.clip(d.argmin(axis=1), 1, len(self.middle)-2)
        s = np.concatenate([[0], np.cumsum(np.abs(np.diff(self.middle)))])
        here = s[k]+((z-self.middle[k])*np.conj(self.along[k])).real
        return np.column_stack([np.interp(here, s, self.speed[:, c]) for c in range(2)])


# ---- Scores

def section_scores(prefix, thickness, cells, add, halves=1500):
    name = f"NACA 00{100*thickness:.0f}, {cells} cells"
    pieces = Pieces(prefix, 1/cells)
    pieces.only((pieces.at[:, 0] < FRONT) & pieces.good)
    radius = 1.1019*thickness**2
    exact = Section(thickness, halves)
    where = pieces.at[:, None, 0]+pieces.h*pieces.place[..., 0]+1j*(pieces.at[:, None, 2]+pieces.h*pieces.place[..., 2])
    potential = np.zeros((*where.shape, 2))
    potential[pieces.used], inside = exact.outer(where[pieces.used])
    def focus(y):
        return np.full(np.shape(y), radius/2+0j), np.ones(np.shape(y), complex)
    real = at_the_wall(pieces, thickness)
    root, root_real = root_coordinates(pieces, focus), root_coordinates(real, focus)
    add(f"{name}: the pieces' largest distance from the real wall, in cells", np.linalg.norm(real.at-pieces.at, axis=1).max()*cells)
    wall = np.abs(exact.wall(pieces.at[:, 0]+1j*pieces.at[:, 2]))
    add(f"{name}: share of the fits' cells with their centre inside the wing", inside.mean())
    profile = {}
    for c, stream in enumerate(STREAMS):
        known = pieces.known[..., c]
        off = np.sqrt((pieces.size*wall[:, c]**2).sum())
        speeds, errors = {}, {}
        for key, value, coordinates in (("A", pieces.value[..., c], None), ("B", potential[..., c], None),
                                        ("C", pieces.value[..., c], root), ("D", potential[..., c], root),
                                        ("E", pieces.value[..., c], root_real), ("F", potential[..., c], root_real), ("G", pieces.value[..., c], None)):
            u, good, weak = fit(real if key in "EFG" else pieces, value, known, coordinates)
            speeds[key] = np.linalg.norm(u, axis=1)
            errors[key] = math.sqrt((pieces.size*(speeds[key]-wall[:, c])**2).sum())/off
            if key == "A":
                add(f"{name}, stream {stream}: the fit repeated against the program's, largest difference", np.abs(u-pieces.found[..., c]).max(), 1e-6)
            add(f"{name}, stream {stream}: pieces fitted by a plane, {key}", weak)
        words = dict(A="the program's fit", B="the program's fit, exact r", C="square-root coordinates", D="square-root coordinates, exact r",
                     E="square-root coordinates at the real wall", F="square-root coordinates at the real wall, exact r", G="the program's fit at the real wall")
        for key, word in words.items():
            add(f"{name}, stream {stream}: error of the speed, {word} ({key})", errors[key])
        add(f"{name}, stream {stream}: B over A", errors["B"]/errors["A"], (.8, 1.25))
        add(f"{name}, stream {stream}: D over B", errors["D"]/errors["B"], .2)
        add(f"{name}, stream {stream}: C over A", errors["C"]/errors["A"], .33)
        add(f"{name}, stream {stream}: F over B", errors["F"]/errors["B"], .2)
        add(f"{name}, stream {stream}: E over A", errors["E"]/errors["A"], .33)
        apart = (pieces.value[..., c]-potential[..., c])[pieces.used]*cells
        add(f"{name}, stream {stream}: r in the cells against the exact one, over one cell, root mean square", (apart-np.median(apart)).std())
        profile[stream] = (pieces.at[:, 0], pieces.at[:, 2], wall[:, c], speeds)
    add(f"{name}: distance from the nose to the singularity, in cells", radius/2*cells)
    return profile


def wing_focus(wing):
    """Of the turboprop-like wing's own formula: straight lines join its root and tip sections."""
    def focus(y):
        part = np.asarray(y)/wing.tip
        chord = np.interp(y, wing.stations[:, 0], wing.stations[:, 1])+1j*np.interp(y, wing.stations[:, 0], wing.stations[:, 2])
        thick = .18+part*(.13*SHAPE["taper"]-.18)               # over the root chord
        e = chord/np.abs(chord)
        nose = 1+wing.lean*np.asarray(y)+1j*wing.rise*np.asarray(y)-chord
        return nose+.5*1.1019*thick**2/np.abs(chord)*e, e
    return focus


def wing_scores(folder, wing, add):
    focus = wing_focus(wing)
    found = {}
    for cells in CELLS:
        pieces = Pieces(folder/f"wing-{cells}", 1/cells)
        f, e = focus(pieces.at[:, 1])
        chord = np.interp(pieces.at[:, 1], wing.stations[:, 0], np.hypot(wing.stations[:, 1], wing.stations[:, 2]))
        tail = 1+wing.lean*pieces.at[:, 1]+1j*wing.rise*pieces.at[:, 1]
        local = (pieces.at[:, 0]+1j*pieces.at[:, 2]-tail)/(e*chord)+1
        keep = pieces.good & (pieces.at[:, 1] < .92*wing.tip) & (pieces.at[:, 1] > 3/cells)       # the rows at the root use mirrored cells
        pieces.only(keep)
        place = (np.sign(local.imag)*np.sqrt(np.maximum(local.real, 0)))[keep]      # smooth around the nose
        cp = {}
        for key, coordinates in (("the program's fit", None), ("square-root coordinates", root_coordinates(pieces, focus))):
            u, good, weak = fit(pieces, pieces.value[..., 2], pieces.known[..., 2], coordinates)
            cp[key] = np.where(good, 1-(u**2).sum(axis=1), np.nan)
            add(f"wing, {cells} cells, {key}: pieces without a fit", (~good).sum())
            if coordinates is None:
                add(f"wing, {cells} cells: the fit repeated against the program's, largest difference", np.abs(u-pieces.found[..., 2]).max(), 1e-6)
        found[cells] = (pieces, place, cp)
    coarse, place, cp = found[64]
    fine, there, cp_fine = found[128]
    rows, rows_fine = np.floor(coarse.at[:, 1]*64).astype(int), np.floor(fine.at[:, 1]*128).astype(int)
    change = {key: np.full(len(place), np.nan) for key in cp}
    for row in np.unique(rows):
        here = np.flatnonzero((rows == row) & (place**2 < FRONT) & (coarse.at[:, 1] < .9*wing.tip))
        for key in cp:
            both = []
            for r in (2*row, 2*row+1):                          # the two finer rows beside the middle of the coarse one
                k = np.flatnonzero((rows_fine == r) & np.isfinite(cp_fine[key]))
                if len(k) > 5:
                    k = k[np.argsort(there[k])]
                    both.append(np.interp(place[here], there[k], cp_fine[key][k]))
            if both:
                change[key][here] = cp[key][here]-np.mean(both, axis=0)
    size = {}
    for key, d in change.items():
        size[key] = math.sqrt(np.nanmean(d**2))
        add(f"wing, change of the pressure coefficient from 64 to 128 cells, first 10%, {key}: root mean square", size[key])
        add(f"wing, change of the pressure coefficient from 64 to 128 cells, first 10%, {key}: largest", np.nanmax(np.abs(d)))
        for low, high in ((0, .01), (.01, .02), (.02, .05), (.05, .1)):
            band = (place**2 >= low) & (place**2 < high)
            add(f"wing, change from 64 to 128 cells, {100*low:.0f}% to {100*high:.0f}% of the chord, {key}: root mean square", math.sqrt(np.nanmean(d[band]**2)))
    add("wing, change from 64 to 128 cells: square-root coordinates over the program's fit", size["square-root coordinates"]/size["the program's fit"], .33)
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("exe", type=Path)
    parser.add_argument("--processes", type=int, default=6)
    parser.add_argument("--out", type=Path, default=ROOT/"build/nose")
    parser.add_argument("--saved", action="store_true", help="score the output in --out without running anything")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if not args.saved:
        write_stl(out/"wing.stl", wing_mesh(11., .18, 96, 40, **SHAPE))      # the turboprop-like wing of surface.py, by way of a file as there
        write_wing(out/"wing.txt", prepare(read_stl(out/"wing.stl")))
        for old in out.glob("*-nose-*.bin"):
            old.unlink()
        for cells in CELLS:
            for t in SECTIONS:
                solve(args.exe.resolve(), args.processes, dict(section=1, thickness=t, cells=cells, fit=0, nose=.12), out/f"section-{100*t:.0f}-{cells}")
            solve(args.exe.resolve(), args.processes, dict(mesh=(out/"wing.txt").as_posix(), first=.0625, cells=cells, fit=0, nose=.12), out/f"wing-{cells}")
    wing, table = read_wing(out/"wing.txt"), []

    def add(name, value, limit=None):
        met = "" if limit is None else "met" if (limit[0] <= value <= limit[1] if isinstance(limit, tuple) else value <= limit) else "not met"
        table.append((name, f"{value:.6g}", "" if limit is None else f"{limit[0]} to {limit[1]}" if isinstance(limit, tuple) else limit, met))
        print(*table[-1], sep=" | ")
    profile = []
    for t in SECTIONS:
        for cells in CELLS:
            for stream, (x, z, exact, speeds) in section_scores(out/f"section-{100*t:.0f}-{cells}", t, cells, add).items():
                profile += [(f"{100*t:.0f}", cells, stream, *(f"{v:.5g}" for v in row)) for row in zip(x, z, exact, *(speeds[k] for k in "ACE"))]
    with (HERE/"nose-profile.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("section", "cells", "stream", "x", "z", "exact", "program", "root", "root_wall"))
        writer.writerows(profile)
    wing_scores(out, wing, add)
    with (HERE/"nose-results.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("quantity", "value", "limit", "result"))
        writer.writerows(table)


if __name__ == "__main__":
    main()
