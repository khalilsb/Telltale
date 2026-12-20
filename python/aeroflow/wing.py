"""Independent finite-wing references: a Glauert lifting line and a ring-vortex lattice.

Neither shares code with `aero-wing` (src/wing.cpp). The lifting line is Prandtl's
theory solved by Glauert's Fourier series. The lattice builds the same surface, but
from closed vortex rings and a horseshoe wake, with its own Biot-Savart sums and its
own Trefftz plane, so that the two codes check each other to round-off.

Axes and units follow `aero-wing`: x downstream, y to the right tip, z up; free-stream
speed 1 and density 1.
"""
import json
import math
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

TOLERANCE = 1e-10   # relative distance to a vortex line that induces nothing


def glauert(chord, span, alpha, *, twist=None, zero_lift=0., slope=2*math.pi, terms=120):
    """Prandtl's lifting line by Glauert's method.

    chord(y) and twist(y) (radians) are vectorised functions of the span position.
    alpha and zero_lift are in radians. Returns CL, CDi, the span efficiency e, the
    aspect ratio, and the circulation as a function of y (per unit speed).
    """
    n = np.arange(1, terms+1)
    theta = n*math.pi/(terms+1)
    y = -span/2*np.cos(theta)
    c = chord(y)
    local = alpha+(twist(y) if twist else 0.)-zero_lift
    sines = np.sin(np.outer(theta, n))
    matrix = sines*(4*span/(slope*c))[:, None]+sines*n[None, :]/np.sin(theta)[:, None]
    a = np.linalg.solve(matrix, local*np.ones_like(theta))
    fine = np.linspace(-span/2, span/2, 400001)
    area = np.trapezoid(chord(fine), fine)
    aspect = span**2/area
    cl = math.pi*aspect*a[0]
    cdi = math.pi*aspect*float(np.sum(n*a**2))

    def circulation(yy):
        th = np.arccos(np.clip(-2*np.asarray(yy)/span, -1, 1))
        return 2*span*np.sin(np.outer(th, n))@a

    return cl, cdi, (cl*cl/(math.pi*aspect*cdi) if cdi > 0 else 1.), aspect, circulation


def freestream(alpha_degrees, beta_degrees=0.):
    a, b = math.radians(alpha_degrees), math.radians(beta_degrees)
    return np.array([math.cos(a)*math.cos(b), -math.sin(b), math.sin(a)*math.cos(b)])


def _section(sections, y):
    """Linear interpolation of the right-half sections at |y|."""
    s = np.array([[d["y"], d.get("x_leading", 0.), d.get("z", 0.), d["chord"], d.get("twist", 0.)]
                  for d in sections])
    a = abs(y)
    return [float(np.interp(a, s[:, 0], s[:, k])) for k in (1, 2, 3, 4)]


@dataclass
class Lattice:
    nodes: np.ndarray       # (rows+1, strips+1, 3)
    fraction: np.ndarray    # control point position across each strip
    turn: np.ndarray        # per row and strip, radians: slope angle of the mean line at the control point minus the panel's
    area: float             # projected on z = 0
    span: float

    @property
    def rows(self):
        return self.nodes.shape[0]-1

    @property
    def strips(self):
        return self.nodes.shape[1]-1


def lattice(case, half=False):
    """The lattice `aero-wing` builds for a case dictionary, or the right half alone."""
    sections = case["sections"]
    settings = case.get("lattice", {})
    rows = settings.get("chordwise", 4)
    semi = sections[-1]["y"]
    if half and settings.get("spacing", "cosine") == "cosine":
        n = settings.get("spanwise", 40)
        edges = semi*np.sin(np.pi*np.arange(n+1)/(2*n))**2
        fraction = (semi*np.sin(np.pi*(np.arange(n)+.5)/(2*n))**2-edges[:-1])/np.diff(edges)
    elif settings.get("spacing", "cosine") == "cosine":
        n = settings.get("spanwise", 40)
        edges = -semi*np.cos(np.pi*np.arange(n+1)/n)
        edges[n//2] = 0.
        mid = -semi*np.cos(np.pi*(np.arange(n)+.5)/n)
        fraction = (mid-edges[:-1])/np.diff(edges)
    else:
        right = np.array([d["y"] for d in sections])
        edges = right if half else np.concatenate([-right[:0:-1], right])
        fraction = np.full(len(edges)-1, .5)
    stations = [d["y"] for d in sections]
    lines = [d.get("camber", case.get("camber", {})) for d in sections]

    def across(of_line, xi, y):
        # A property of the mean line at each section, then linearly along the span.
        return float(np.interp(abs(y), stations, [of_line(c.get("maximum", 0.), c.get("position", .4), xi) for c in lines]))

    def height(m, p, xi):
        return m/p**2*(2*p*xi-xi**2) if xi < p else m/(1-p)**2*(1-2*p+2*p*xi-xi**2)

    def gradient(m, p, xi):
        return (2*m/p**2 if xi < p else 2*m/(1-p)**2)*(p-xi)

    def turn(row, y):
        # By complex numbers: the argument of one direction over the other.
        front, at, back = row/rows, (row+.75)/rows, (row+1)/rows
        rise = across(height, back, y)-across(height, front, y)
        return float(np.angle((1+1j*across(gradient, at, y))/(back-front+1j*rise)))

    nodes = np.zeros((rows+1, len(edges), 3))
    for k, y in enumerate(edges):
        x_le, z_le, c, twist = _section(sections, y)
        th = math.radians(twist)
        for i in range(rows+1):
            xi = i/rows
            x, z = c*xi, c*across(height, xi, y)
            nodes[i, k] = (x_le+x*math.cos(th)+z*math.sin(th), y, z_le-x*math.sin(th)+z*math.cos(th))
    a, b = nodes[:-1, :-1], nodes[:-1, 1:]
    d, c = nodes[1:, :-1], nodes[1:, 1:]
    area = .5*float(np.abs(np.cross(c-a, b-d)[..., 2]).sum())
    return Lattice(nodes, fraction, np.array([[turn(i, y) for y in .5*(edges[:-1]+edges[1:])] for i in range(rows)]), area, semi if half else 2*semi)


def _segments(points, a, b):
    """Velocity at each point of unit-circulation segments a -> b: shape (points, segments, 3)."""
    r1 = points[:, None, :]-a[None, :, :]
    r2 = points[:, None, :]-b[None, :, :]
    r0 = b-a
    c = np.cross(r1, r2)
    c2 = np.einsum("...k,...k", c, c)
    l1 = np.linalg.norm(r1, axis=-1)
    l2 = np.linalg.norm(r2, axis=-1)
    small = (c2 <= TOLERANCE**2*np.einsum("sk,sk->s", r0, r0)[None, :]*(l1**2+l2**2)) | (l1 == 0) | (l2 == 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        k = np.einsum("sk,psk->ps", r0, r1/l1[..., None]-r2/l2[..., None])/(4*np.pi*c2)
    k[small] = 0.
    return k[..., None]*c


def _semi_infinite(points, a, t):
    r = points[:, None, :]-a[None, :, :]
    c = np.cross(t, r)
    c2 = np.einsum("...k,...k", c, c)
    length = np.linalg.norm(r, axis=-1)
    small = (length == 0) | (c2 <= TOLERANCE**2*length**2)
    with np.errstate(divide="ignore", invalid="ignore"):
        k = (1+(r@t)/length)/(4*np.pi*c2)
    k[small] = 0.
    return k[..., None]*c


def _rings(lat):
    """Every straight piece of every vortex ring: start, end, ring index; then the wake legs."""
    nodes, rows, strips = lat.nodes, lat.rows, lat.strips
    quarter = np.concatenate([nodes[:-1]+.25*(nodes[1:]-nodes[:-1]), nodes[-1:]], axis=0)
    starts, ends, owner = [], [], []

    def add(a, b, ring):
        if np.linalg.norm(b-a) > 0:
            starts.append(a)
            ends.append(b)
            owner.append(ring)

    for i in range(rows):
        for j in range(strips):
            ring = i*strips+j
            add(quarter[i, j], quarter[i, j+1], ring)                   # front, towards +y
            add(quarter[i, j+1], nodes[i+1, j+1], ring)                 # right side, downstream
            add(nodes[i+1, j+1], quarter[i+1, j+1], ring)
            if i+1 < rows:
                add(quarter[i+1, j+1], quarter[i+1, j], ring)           # back; the wake replaces it on the last row
            add(quarter[i+1, j], nodes[i+1, j], ring)                   # left side, upstream
            add(nodes[i+1, j], quarter[i, j], ring)
    wake_start, wake_sign, wake_owner = [], [], []
    for j in range(strips):
        ring = (rows-1)*strips+j
        wake_start += [nodes[-1, j+1], nodes[-1, j]]
        wake_sign += [1., -1.]
        wake_owner += [ring, ring]
    return (np.array(starts), np.array(ends), np.array(owner),
            np.array(wake_start), np.array(wake_sign), np.array(wake_owner))


def controls(lat):
    """Control points and unit normals, one row per panel."""
    nodes = lat.nodes
    a, b = nodes[:-1, :-1], nodes[:-1, 1:]
    d, c = nodes[1:, :-1], nodes[1:, 1:]
    left, right = a+.75*(d-a), b+.75*(c-b)
    control = (left+lat.fraction[None, :, None]*(right-left)).reshape(-1, 3)
    normal = np.cross(c-a, b-d).reshape(-1, 3)
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    # Where the chord direction t of constant y turns by an angle towards m, the normal gains the part of the gradient
    # of the chord fraction, which is square to the line through the control points, that keeps it square to t.
    def dot(u, v):
        return np.sum(u*v, axis=1, keepdims=True)
    t_chord = (c+d-a-b).reshape(-1, 3)
    t_chord /= np.linalg.norm(t_chord, axis=1)[:, None]
    m = np.column_stack([-t_chord[:, 2], np.zeros(len(t_chord)), t_chord[:, 0]])
    gradient = np.cross((right-left).reshape(-1, 3), normal)
    gradient /= dot(gradient, t_chord)
    slope = np.tan(lat.turn.reshape(-1))[:, None]
    normal = normal-slope*dot(m, normal)/(1+slope*dot(m, gradient))*gradient
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    return control, normal


def solve(case, alpha, beta=0., circulation=None):
    """Horseshoe circulation per panel (row-major, as `aero-wing`), and the loads."""
    lat = lattice(case)
    t = freestream(alpha, beta)
    nodes, rows, strips = lat.nodes, lat.rows, lat.strips
    control, normal = controls(lat)
    s0, s1, owner, w0, wsign, wowner = _rings(lat)
    n = rows*strips

    def ring_velocities(points):
        v = np.zeros((len(points), n, 3))
        np.add.at(v, (slice(None), owner), _segments(points, s0, s1))
        np.add.at(v, (slice(None), wowner), wsign[None, :, None]*_semi_infinite(points, w0, t))
        return v

    if circulation is None:
        influence = np.einsum("pnk,pk->pn", ring_velocities(control), normal)
        ring = np.linalg.solve(influence, -normal@t)
    else:
        ring = np.cumsum(np.asarray(circulation).reshape(rows, strips), axis=0).ravel()
    horseshoe = (ring.reshape(rows, strips)-np.vstack([np.zeros(strips), ring.reshape(rows, strips)[:-1]])).ravel()

    # Near field: Kutta-Joukowski on every piece of every ring at its midpoint.
    mid = .5*(s0+s1)
    velocity = t+np.einsum("pnk,n->pk", ring_velocities(mid), ring)
    pieces = ring[owner][:, None]*np.cross(velocity, s1-s0)
    force = pieces.sum(axis=0)
    lift_axis = np.cross(t, [0., 1., 0.])
    lift_axis /= np.linalg.norm(lift_axis)
    side_axis = np.cross(lift_axis, t)
    q_area = .5*lat.area
    near = {"lift": force@lift_axis/q_area, "drag": force@t/q_area, "side": force@side_axis/q_area,
            "x": force[0]/q_area, "z": force[2]/q_area,      # and the two parts of the pitching moment about the origin
            "z_fx": mid[:, 2]@pieces[:, 0]/q_area, "x_fz": mid[:, 0]@pieces[:, 2]/q_area}
    strip_circulation = ring.reshape(rows, strips)[-1]
    far = trefftz(nodes[-1], strip_circulation, t, lat.fraction)
    far = {k: v/q_area for k, v in far.items()}
    return horseshoe, near, far, lat


def trefftz(trace, strip_circulation, t, fraction):
    """Far-field lift, drag and side force (per unit density and speed) of the wake
    leaving `trace` along t, with the normal wash taken at `fraction` across each strip."""
    lift_axis = np.cross(t, [0., 1., 0.])
    lift_axis /= np.linalg.norm(lift_axis)
    side_axis = np.cross(lift_axis, t)       # side, lift, t is right-handed
    z = trace@side_axis+1j*(trace@lift_axis)
    shed = np.concatenate([[0.], strip_circulation])-np.concatenate([strip_circulation, [0.]])
    at = z[:-1]+fraction*np.diff(z)
    w = (1j*shed[None, :]/(2*np.pi*np.conj(at[:, None]-z[None, :]))).sum(axis=1)
    ds = np.diff(z)
    lift = float(np.sum(strip_circulation*ds.real))
    side = float(np.sum(strip_circulation*-ds.imag))
    drag = float(-.5*np.sum(strip_circulation*(-w.real*ds.imag+w.imag*ds.real)))
    return {"lift": lift, "drag": drag, "side": side}


def elliptic(aspect_ratio, spanwise, chordwise, *, span=2., alpha=(2.,)):
    """A flat elliptic wing with a straight quarter-chord line, its sections at the
    lattice's cosine edges so that the lattice chords are exact there."""
    root = 4*span/(math.pi*aspect_ratio)
    sections = []
    for k in range(spanwise//2, spanwise+1):
        y = 0. if 2*k == spanwise else -span/2*math.cos(math.pi*k/spanwise)
        c = root*math.sqrt(max(0., 1-(2*y/span)**2)) if k < spanwise else 0.
        sections.append({"y": y, "x_leading": -c/4, "chord": c})
    return {"sections": sections, "lattice": {"chordwise": chordwise, "spanwise": spanwise},
            "alpha": list(alpha)}


def run(exe, case):
    """Run `aero-wing` on a case dictionary and return its result."""
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"wing.json"
        path.write_text(json.dumps(case), encoding="utf-8")
        done = subprocess.run([str(Path(exe).resolve()), "--case", str(path), "--out", "-"], capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f"aero-wing failed: {done.stderr.strip()}")
    return json.loads(done.stdout)
