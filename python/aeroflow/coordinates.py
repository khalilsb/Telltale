"""Turn an airfoil name or coordinate file into a case for aero-solve.

A section passes through four steps: read the points as one loop, put the
trailing edge on y = 0, fit a cubic spline, and place panels that are close
together at the nose and the tail. It is moved and scaled but never rotated,
so incidence keeps the meaning it has in the file.

The nose is where the contour crosses the line through the trailing edge. If
the sides cross that line elsewhere, as the lower side of a section with aft
camber does, the nose is the point farthest from the trailing edge instead.
The case then gives the nose by its index and asks the solver to turn the
section about its trailing edge for the solve (`frame: trailing_edge_bisector`);
the surface and the loads come back in the frame of the file.
"""
import copy
import json
import math
from pathlib import Path
import re

import numpy as np

from .plotting import ROOT

CLOSED = 1e-6  # trailing-edge gap, as a fraction of chord, that counts as closed


class CoordinateError(ValueError):
    """The points cannot be used. The message says why and what to do."""


def naca4(code, per_side=400, closed=True):
    """A four-digit section as a loop, with the closed trailing edge.

    The original thickness formula leaves the trailing edge 0.25% of chord
    open at 12% thickness. The last coefficient is -0.1036 here instead of
    -0.1015, which closes it. `closed=False` keeps -0.1015, as most files do.
    """
    if not re.fullmatch(r"\d{4}", code) or code[2:] == "00":
        raise CoordinateError(f"NACA {code}: only four-digit sections such as 0012 or 2412 are built in")
    m, p, t = int(code[0])/100, int(code[1])/10, int(code[2:])/100
    if bool(m) != bool(p):
        raise CoordinateError(f"NACA {code}: camber and its position must both be zero or both be nonzero")
    x = (1-np.cos(np.linspace(0, math.pi, per_side+1)))/2
    last = .1036 if closed else .1015
    half = 5*t*(.2969*np.sqrt(x)+x*(-.1260+x*(-.3516+x*(.2843-last*x))))
    if closed:
        half[-1] = 0.
    camber, slope = np.zeros_like(x), np.zeros_like(x)
    if m:
        fore = x < p
        camber = np.where(fore, m/p**2*(2*p*x-x**2), m/(1-p)**2*(1-2*p+2*p*x-x**2))
        slope = np.where(fore, 2*m/p**2*(p-x), 2*m/(1-p)**2*(p-x))
    angle = np.arctan(slope)
    normal = np.column_stack((-np.sin(angle), np.cos(angle)))*half[:, None]
    middle = np.column_stack((x, camber))
    return np.vstack(((middle+normal)[::-1], (middle-normal)[1:]))


def read(path):
    """Read (x, y) rows as one loop from the trailing edge around the nose.

    Two layouts are common: a single loop, and two blocks that each run from
    the nose to the tail. The points themselves show which one it is.
    """
    rows = []
    for number, line in enumerate(Path(path).read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        words = line.replace(",", " ").split()
        try:
            values = [float(w) for w in words]
        except ValueError:
            if rows:
                raise CoordinateError(f"line {number}: expected two numbers, found {line.strip()!r}") from None
            continue  # title
        if not values:
            continue
        if len(values) != 2 or not all(map(math.isfinite, values)):
            if rows:
                raise CoordinateError(f"line {number}: expected two numbers, found {line.strip()!r}")
            continue
        rows.append(values)
    # Two-block files usually give the number of points in each block first.
    if len(rows) > 2 and all(v > 1 and v == int(v) for v in rows[0]) and sum(rows[0]) == len(rows)-1:
        first = int(rows[0][0])
        return _join(np.array(rows[1:1+first]), np.array(rows[1+first:]))
    if len(rows) < 10:
        raise CoordinateError(f"found {len(rows)} points, expected at least 10")
    pts = np.array(rows)
    x = pts[:, 0]
    span = np.ptp(x)
    if not span > 0:
        raise CoordinateError("all points have the same x")
    if x[0]-x.min() < .05*span:
        # Starts at the nose. The second block begins with the jump back to it.
        jump = int(np.argmin(np.diff(x)))
        if x[jump]-x[jump+1] < .9*span:
            raise CoordinateError("points start at the nose but do not form two nose-to-tail blocks")
        return _join(pts[:jump+1], pts[jump+1:])
    if x.max()-x[0] > .05*span:
        raise CoordinateError("points must start at the trailing edge, or be two nose-to-tail blocks")
    return pts


def _join(a, b):
    """One loop from two nose-to-tail blocks. The shared nose point is used once."""
    for block in (a, b):
        if len(block) < 5 or block[-1, 0]-block[0, 0] < .9*np.ptp(np.r_[a[:, 0], b[:, 0]]):
            raise CoordinateError("expected two blocks that each run from the nose to the tail")
    return np.vstack((a[::-1], b[1:] if np.allclose(a[0], b[0], atol=1e-9) else b))


def _area(pts):
    x, y = pts.T
    return .5*float(np.sum(x*np.roll(y, -1)-np.roll(x, -1)*y))


class Spline:
    """Cubic spline through points, in distance along the chords between them.

    The third derivative is continuous at the second and second-last points
    (not-a-knot), so the ends need no assumed slope.
    """

    def __init__(self, pts):
        self.p = np.asarray(pts, float)
        step = np.hypot(*np.diff(self.p, axis=0).T)
        if not (step > 0).all():
            k = int(np.argmin(step))
            raise CoordinateError(f"repeated point {tuple(map(float, self.p[k]))}")
        self.s = np.r_[0., np.cumsum(step)]
        n, h = len(self.p), step
        matrix, rhs = np.zeros((n, n)), np.zeros((n, 2))
        for k in range(1, n-1):
            matrix[k, k-1:k+2] = h[k-1], 2*(h[k-1]+h[k]), h[k]
            rhs[k] = 6*((self.p[k+1]-self.p[k])/h[k]-(self.p[k]-self.p[k-1])/h[k-1])
        matrix[0, :3] = h[1], -(h[0]+h[1]), h[0]
        matrix[-1, -3:] = h[-1], -(h[-2]+h[-1]), h[-2]
        self.bend = np.linalg.solve(matrix, rhs)

    def __call__(self, s, derivative=0):
        s = np.asarray(s, float)
        k = np.clip(np.searchsorted(self.s, s, side="right")-1, 0, len(self.p)-2)
        h = (self.s[k+1]-self.s[k])[..., None]
        a, b = (self.s[k+1]-s)[..., None]/h, (s-self.s[k])[..., None]/h
        p, q, u, v = self.p[k], self.p[k+1], self.bend[k], self.bend[k+1]
        if derivative == 0:
            return a*p+b*q+((a**3-a)*u+(b**3-b)*v)*h**2/6
        if derivative == 1:
            return (q-p)/h+((1-3*a**2)*u+(3*b**2-1)*v)*h/6
        return a*u+b*v

    def radius(self, s):
        (dx, dy), (ax, ay) = self(s, 1), self(s, 2)
        return math.hypot(dx, dy)**3/abs(dx*ay-dy*ax)


class Section:
    """A closed section with unit chord, its nose at the origin and its tail at (1, 0)."""

    def __init__(self, pts, close=False):
        pts = np.asarray(pts, float)
        if _area(pts) < 0:
            pts = pts[::-1]
        chord = float(np.ptp(pts[:, 0]))
        self.gap, self.moved = 0., 0.
        dx, dy = np.abs(pts[-1]-pts[0])
        if math.hypot(dx, dy) <= CLOSED*chord:
            # The file repeats the trailing edge.
            pts = np.vstack(((pts[0]+pts[-1])/2, pts[1:-1]))
        elif dy > dx:
            # The ends face each other across a blunt edge. Otherwise the file
            # gives a pointed edge once and ends at the first lower point.
            upper_tail, lower_tail = pts[0], pts[-1]
            self.gap = float(upper_tail[1]-lower_tail[1])/chord
            if self.gap < 0:
                raise CoordinateError("the two sides cross at the trailing edge")
            if not close:
                raise CoordinateError(f"the trailing edge is open by {self.gap:.3%} of chord. Use --close to close it: "
                                      f"each side then moves by at most {math.hypot(dx, dy)/chord/2:.3%} of chord, at the tail")
            # Take out a thickness that grows linearly from the nose to the tail. Where the file
            # lays thickness across a sloping mean line, one end lies downstream of the other:
            # each side is then also stretched along x, so that both end at the same point
            # and none lies behind it.
            tail = (upper_tail+lower_tail)/2
            nose = pts[:, 0].min()
            upper = np.arange(len(pts)) <= int(np.argmin(pts[:, 0]))
            end = np.where(upper, upper_tail[0], lower_tail[0])
            ramp = np.clip((pts[:, 0]-nose)/(end-nose), 0., 1.)
            pts = pts+np.column_stack((ramp*(tail[0]-end), np.where(upper, -1., 1.)*ramp*self.gap*chord/2))
            self.moved = math.hypot(dx, dy)/chord/2
            pts = np.vstack((tail, pts[1:-1]))
        pts = pts-pts[0]
        self.spline = Spline(np.vstack((pts, pts[:1])))
        try:
            self.nose, self.by_index = self._nose(), False
        except CoordinateError:
            # The sides cross the chord line: take the leading edge as the point farthest from the tail.
            self.nose, self.by_index = self._farthest(), True
        x = float(self.spline(self.nose)[0])
        self.shift, self.scale = x, -1/x
        self.nose_radius = self.spline.radius(self.nose)*self.scale
        first, last = self.spline([0., self.spline.s[-1]], 1)
        self.tail_angle = math.degrees(math.atan2(-last[1], -last[0])-math.atan2(first[1], first[0])) % 360

    def _nose(self):
        """The one place where the contour crosses y = 0 ahead of the tail."""
        knots = self.spline.s
        s = np.unique(np.concatenate([np.linspace(a, b, 21) for a, b in zip(knots, knots[1:])]))[1:-1]
        y = self.spline(s)[:, 1]
        keep = y != 0
        s, sign = s[keep], np.sign(y[keep])
        turns = np.flatnonzero(np.diff(sign))
        if sign[0] < 0 or sign[-1] > 0 or len(turns) != 1:
            spots = [1-self.spline(s[k])[0]/self.spline.p[:, 0].min() for k in turns]
            where = " and ".join(f"{x:.2f}" for x in spots if x > .005)
            raise CoordinateError("the upper side must stay above the line from nose to tail and the lower side "
                                  f"below it. This contour crosses it at x/c = {where or '1 (the tail)'}. Sections "
                                  "whose lower side rises above that line are not supported yet")
        a, b = s[turns[0]], s[turns[0]+1]
        for _ in range(80):
            middle = (a+b)/2
            a, b = (middle, b) if self.spline(middle)[1] > 0 else (a, middle)
        return (a+b)/2

    def _farthest(self):
        knots = self.spline.s
        s = np.unique(np.concatenate([np.linspace(a, b, 41) for a, b in zip(knots, knots[1:])]))
        k = int(np.argmax(np.hypot(*self.spline(s).T)))
        a, b = s[max(k-1, 0)], s[min(k+1, len(s)-1)]
        far = lambda u: -float(np.hypot(*self.spline(u)))
        for _ in range(100):  # golden section
            c, d = b-(b-a)*.618033988749895, a+(b-a)*.618033988749895
            a, b = (a, d) if far(c) < far(d) else (c, b)
        return (a+b)/2

    def panels(self, count=1024, tail=None):
        return self.wall(count, tail)[0]

    def wall(self, count=1024, tail=None):
        """The panels and the index of the nose among them."""
        return self._wall(count, tail)

    def _wall(self, count, tail):
        """Wall points for `airfoil_points`, closest together at the nose and the tail.

        `tail` is the shortest panel near the tail, as a part of each side's length. The panels are
        even from where the cosine spacing falls below it, so there are fewer than `count` of them."""
        if count < 32 or count % 2:
            raise CoordinateError("panels must be an even number of at least 32")
        half, end = count//2, self.spline.s[-1]
        step = (1-np.cos(np.linspace(0, math.pi, half+1)))/2        # 0 at the tail, 1 at the nose
        if tail is not None:
            if not 0 < tail <= step[half//2+1]-step[half//2]:
                raise CoordinateError("tail must be above 0 and no longer than the panels at mid-chord")
            first = 1+int(np.argmax(np.diff(step) >= tail))
            step = np.r_[np.linspace(0, step[first], 1+max(1, round(step[first]/tail))), step[first+1:]]
            half = len(step)-1
        s = np.r_[step*self.nose, self.nose+(1-step[::-1])[1:-1]*(end-self.nose)]
        pts = (self.spline(s)-(self.shift, 0.))*self.scale
        if self.by_index:
            pts[0], pts[half, 0] = (1., 0.), 0.
            return pts, half
        pts[0], pts[half] = (1., 0.), (0., 0.)
        if not ((pts[1:half, 1] > 0).all() and (pts[half+1:, 1] < 0).all()):
            raise CoordinateError("the sides touch the line from nose to tail. The section may be too thin there")
        return pts, half


def load(source, close=False):
    """A section from a name such as `naca0012` or from a coordinate file."""
    name = re.fullmatch(r"naca[ _-]?(\d+)", str(source).strip().lower())
    if name and not Path(source).is_file():
        return Section(naca4(name[1]), close)
    path = Path(source)
    if not path.is_file():
        raise CoordinateError(f"{source} is neither a file nor a name such as naca0012")
    return Section(read(path), close)


def case(section, name, *, alpha=0., cells=320, box=2.5, panels=1024, tail=None):
    """An inviscid case in free air. The middle of the chord is the middle of the box.

    `tail` is the shortest panel near the trailing edge, see `Section.panels`."""
    setup = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
    del setup["boundary_layer"]
    setup = copy.deepcopy(setup)
    setup["case_id"] = re.sub(r"[^A-Za-z0-9_-]+", "-", name)
    setup["freestream"].update(angle_of_attack_deg=alpha)
    # Keep the Reynolds number of the example when the chord becomes 1.
    setup["freestream"]["dynamic_viscosity"] /= setup["reference"]["length"]
    setup["reference"].update(length=1., area=1., moment_origin=[-.25, 0.])
    pts, nose = section.wall(panels, tail)
    setup["geometry"] = dict(kind="airfoil_points", center=[-.5, 0.], wall_tag="airfoil",
                             points=[[float(x), float(y)] for x, y in pts])
    if section.by_index:
        setup["geometry"].update(nose_index=int(nose), frame="trailing_edge_bisector")
    setup["domain"] = dict(lower=[-box/2, -box/2], upper=[box/2, box/2], farfield="free_air")
    setup["grid"].update(cells=[cells, cells])
    return setup


def write(source, out, *, close=False, **options):
    """Write the case and return a few lines that describe the section."""
    section = load(source, close)
    name = Path(source).stem if Path(source).is_file() else str(source)
    out = Path(out)
    if out.exists():
        raise CoordinateError(f"{out} already exists")
    setup = case(section, name, **options)
    out.write_text(json.dumps(setup, indent=2)+"\n", encoding="utf-8")
    lines = [f"nose radius          {section.nose_radius:.5f} c",
             f"trailing-edge angle  {section.tail_angle:.2f} degrees"]
    if section.by_index:
        lines.append("frame                the sides cross the chord line: solved turned about the trailing edge")
    if section.gap:
        lines.append(f"closed a gap of      {section.gap:.3%} c, moving each side by up to {section.moved:.3%} c")
    cell = (setup["domain"]["upper"][0]-setup["domain"]["lower"][0])/setup["grid"]["cells"][0]
    lines.append(f"grid cell            {cell:.5f} c, {section.nose_radius/cell:.1f} cells per nose radius")
    return lines
