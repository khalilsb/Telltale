"""Independent lattice of several lifting surfaces, to check `aero-aircraft`, and references for the wakes between them.

As in `aeroflow.wing`, the surfaces are made of closed vortex rings with a horseshoe wake. What the two programs share
is the choice of the vortex lines and of the factor `core` for the lines of another surface. The references at the end
are for continuous wakes and share neither.
"""
import json
import math
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from aeroflow import wing


def core(distance, width):
    """Part of a line's velocity that another surface feels. Tends to 1 with the distance, and to 0 as its square on the line."""
    u = (distance/width)**2
    return 1+(2*u-1)*np.exp(-u)


@dataclass
class Placed:
    name: str
    lat: wing.Lattice      # nodes where the surface lies
    control: np.ndarray
    normal: np.ndarray
    width: np.ndarray      # per strip edge


def place(surface):
    vertical = surface.get("vertical", False)
    lat = wing.lattice(surface, half=vertical)
    control, normal = wing.controls(lat)
    strips = np.linalg.norm(np.diff(lat.nodes[0], axis=0)[:, 1:], axis=1)
    width = np.interp(np.arange(len(strips)+1), np.arange(len(strips))+.5, strips)     # the mean of the neighbours ...
    width[1:-1], width[0], width[-1] = .5*(strips[1:]+strips[:-1]), strips[0], strips[-1]
    s = math.radians(surface.get("setting", 0.))
    turn = np.array([[math.cos(s), 0, math.sin(s)], [0, 1, 0], [-math.sin(s), 0, math.cos(s)]])
    if vertical:
        turn = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])@turn
    at = np.array(surface.get("position", [0., 0., 0.]))
    lat.nodes = lat.nodes@turn.T+at
    return Placed(surface["name"], lat, control@turn.T+at, normal@turn.T, width)


def _distances(points, a, b=None, t=None):
    """From each point to each line: a -> b, or from a along t without end."""
    r = points[:, None, :]-a[None, :, :]
    along = b-a if t is None else np.broadcast_to(t, a.shape)
    part = np.einsum("psk,sk->ps", r, along)/np.einsum("sk,sk->s", along, along)[None, :]
    part = np.clip(part, 0, 1 if t is None else None)
    return np.linalg.norm(r-part[..., None]*along[None, :, :], axis=-1)


def solve(case, alpha, beta=0.):
    """Horseshoe circulation of each surface, forces and moments of each, and the far-field forces of all."""
    t = wing.freestream(alpha, beta)
    placed = [place(s) for s in case["surfaces"]]
    systems = []
    for p in placed:
        s0, s1, owner, w0, sign, wake_owner = wing._rings(p.lat)
        # The width beside each piece: that of the strip edge it lies on, or of its strip for the pieces across the stream.
        edge_of = {tuple(x): k for i in range(p.lat.rows+1) for k, x in enumerate(p.lat.nodes[i])}
        for i in range(p.lat.rows):
            quarter = p.lat.nodes[i]+.25*(p.lat.nodes[i+1]-p.lat.nodes[i])
            edge_of |= {tuple(x): k for k, x in enumerate(quarter)}
        ends = np.array([[edge_of[tuple(a)], edge_of[tuple(b)]] for a, b in zip(s0, s1)])
        widths = p.width[ends].mean(axis=1)
        wake_widths = p.width[[edge_of[tuple(a)] for a in w0]]
        systems.append((s0, s1, owner, w0, sign, wake_owner, widths, wake_widths, p.lat.rows*p.lat.strips))

    def velocities(points, k, other):
        s0, s1, owner, w0, sign, wake_owner, widths, wake_widths, n = systems[k]
        pieces, wakes = wing._segments(points, s0, s1), wing._semi_infinite(points, w0, t)
        if other:
            pieces = pieces*core(_distances(points, s0, s1), widths)[..., None]
            wakes = wakes*core(_distances(points, w0, t=t), wake_widths)[..., None]
        v = np.zeros((len(points), n, 3))
        np.add.at(v, (slice(None), owner), pieces)
        np.add.at(v, (slice(None), wake_owner), sign[None, :, None]*wakes)
        return v

    influence = np.block([[np.einsum("pnk,pk->pn", velocities(p.control, k, j != k), p.normal) for k in range(len(placed))]
                          for j, p in enumerate(placed)])
    rings = np.linalg.solve(influence, -np.concatenate([p.normal@t for p in placed]))
    rings = np.split(rings, np.cumsum([s[-1] for s in systems])[:-1])
    reference = case["reference"]
    q_area, about = .5*reference["area"], np.array(case.get("moment_reference", [0., 0., 0.]))
    arms = np.array([reference["span"], reference["chord"], reference["span"]])
    lift_axis = np.cross(t, [0., 1., 0.])
    lift_axis /= np.linalg.norm(lift_axis)
    side_axis = np.cross(lift_axis, t)

    def named(force):
        return {"lift": force@lift_axis/q_area, "drag": force@t/q_area, "side": force@side_axis/q_area}

    out = {"circulation": [], "surfaces": []}
    for j, p in enumerate(placed):
        s0, s1, owner = systems[j][:3]
        mid = .5*(s0+s1)
        v = t+sum(np.einsum("pnk,n->pk", velocities(mid, k, j != k), rings[k]) for k in range(len(placed)))
        pieces = rings[j][owner][:, None]*np.cross(v, s1-s0)
        out["surfaces"].append({"name": p.name, "near_field": named(pieces.sum(axis=0)),
                                "moment": np.cross(mid-about, pieces).sum(axis=0)/(q_area*arms)})
        grid = rings[j].reshape(p.lat.rows, -1)
        out["circulation"].append(np.diff(grid, axis=0, prepend=0).ravel())

    # Trefftz plane, as complex numbers: side + i lift.
    z = [p.lat.nodes[-1]@side_axis+1j*(p.lat.nodes[-1]@lift_axis) for p in placed]
    last = [g.reshape(p.lat.rows, -1)[-1] for g, p in zip(rings, placed)]
    far = np.zeros(3)
    for j, p in enumerate(placed):
        at = z[j][:-1]+p.lat.fraction*np.diff(z[j])
        w = np.zeros(len(at), complex)
        for k, other in enumerate(placed):
            gap = at[:, None]-z[k][None, :]
            part = core(np.abs(gap), other.width) if j != k else 1.
            shed = -np.diff(last[k], prepend=0., append=0.)
            w += (1j*shed*part/(2*np.pi*np.conj(gap))).sum(axis=1)
        ds = np.diff(z[j])
        far += [np.sum(last[j]*ds.real), -.5*np.sum(last[j]*(w.imag*ds.real-w.real*ds.imag)), -np.sum(last[j]*ds.imag)]
    out["far_field"] = dict(zip(("lift", "drag", "side"), far/q_area))
    return out


def run(exe, case):
    """Run `aero-aircraft` on a case dictionary and return its result."""
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"case.json"
        path.write_text(json.dumps(case), encoding="utf-8")
        done = subprocess.run([str(exe), "--case", str(path), "--out", "-"], capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f"aero-aircraft failed: {done.stderr.strip()}")
    return json.loads(done.stdout)


def wake_of_elliptic_load(y, z, span=1.):
    """Downwash far downstream of an elliptic load, over its value in the wake, at the side and height (y, z).

    The wake is a flat sheet, and the flow across the stream is that of a plate moving square to itself:
    velocity potential Im sqrt(zeta^2 - b^2/4) beside that of the plate's motion.
    """
    zeta = np.asarray(y)+1j*np.asarray(z)
    root = np.sqrt(zeta-span/2+0j)*np.sqrt(zeta+span/2+0j)      # cut along the sheet
    with np.errstate(divide="ignore", invalid="ignore"):
        return (1-zeta/root).real


def biplane_factor(gap, n=2000):
    """Prandtl's interference factor of two equal elliptic loads, one above the other: the drag one causes on the other
    over its own. gap is in spans."""
    theta = np.pi*(np.arange(n)+.5)/n                # int g w dy with g = sin(theta), y = cos(theta)/2
    y = .5*np.cos(theta)
    return float(np.sum(np.sin(theta)**2*wake_of_elliptic_load(y, gap))/np.sum(np.sin(theta)**2))
