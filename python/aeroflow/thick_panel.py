"""Potential flow around a wing with real thickness: constant source and doublet panels (Morino's method).

A reference for the strips of `aero-wing`, independent of them and of the vortex lattice. The
perturbation potential phi on a body in a stream U satisfies, at any point P inside the body,

    0 = integral over the body of  [phi d/dn(1/r) - (1/r) dphi/dn]  +  integral over the wake of  jump d/dn(1/r),

with n out of the body and dphi/dn = -U.n. The wake leaves the trailing edge along the stream and
carries the jump of the total potential at that edge, which is the strip's circulation.

The part of U across the wing is moved into the unknown, psi = phi + U_z z. Green's identity for z
inside the body turns its sources into 4 pi U_z z(P), so nothing about it is left to the panels, and the two
tail panels of a strip, whose centres share x but not z, give the jump directly. With `form="sources"` the
equation is solved as written above instead. Both tend to the same answer, this one from further away.

The result is a circulation. Near the tip of a thick wing the lift of a strip from its pressures need not be
rho U times it, because the surface flow there also runs spanwise; only the total lift follows from it.
"""
from concurrent.futures import ThreadPoolExecutor
import math

import numpy as np

from .parallel import workers


def solid_angle(points, corners):
    """Signed solid angle of flat polygons (n, k, 3) from points (p, 3): positive from behind the normal."""
    total = 0.
    r = corners[None]-points[:, None, None]                       # p, n, k, 3
    size = np.linalg.norm(r, axis=-1)
    for k in range(1, corners.shape[1]-1):
        a, b, c = r[:, :, 0], r[:, :, k], r[:, :, k+1]
        la, lb, lc = size[:, :, 0], size[:, :, k], size[:, :, k+1]
        top = np.einsum("...i,...i", a, np.cross(b, c))
        bottom = (la*lb*lc+np.einsum("...i,...i", a, b)*lc+np.einsum("...i,...i", a, c)*lb
                  + np.einsum("...i,...i", b, c)*la)
        total = total+2*np.arctan2(top, bottom)
    return total


def inverse_distance(points, corners, normal, angle):
    """Integral of 1/r over flat polygons, given their solid angles."""
    r = corners[None]-points[:, None, None]
    size = np.linalg.norm(r, axis=-1)
    height = np.einsum("pni,ni->pn", r[:, :, 0], normal)
    total = -np.abs(height)*np.abs(angle)
    count = corners.shape[1]
    for k in range(count):
        edge = corners[:, (k+1) % count]-corners[:, k]
        length = np.linalg.norm(edge, axis=-1)
        real = length > 1e-14
        along = edge/np.where(real, length, 1)[:, None]
        outward = np.cross(along, normal)
        distance = np.einsum("pni,ni->pn", r[:, :, k], outward)
        near = size[:, :, k]+size[:, :, (k+1) % count]
        total += np.where(real & (near > length), distance*np.log((near+length)/np.maximum(near-length, 1e-300)), 0.)
    return total


def panels(corners):
    """Centroid and outward unit normal of flat quadrilaterals given counter-clockwise from outside."""
    cross = np.cross(corners[:, 2]-corners[:, 0], corners[:, 3]-corners[:, 1])
    first = np.linalg.norm(np.cross(corners[:, 1]-corners[:, 0], corners[:, 2]-corners[:, 0]), axis=1)
    second = np.linalg.norm(np.cross(corners[:, 2]-corners[:, 0], corners[:, 3]-corners[:, 0]), axis=1)
    centre = (first[:, None]*(corners[:, 0]+corners[:, 1]+corners[:, 2])
              + second[:, None]*(corners[:, 0]+corners[:, 2]+corners[:, 3]))/(3*(first+second))[:, None]
    return centre, cross/np.linalg.norm(cross, axis=1)[:, None]


MIRROR = np.array([1., -1., 1.])


def influence(points, corners, normal, mirror, batch=32):
    """Solid angles and integrals of 1/r of a closed body's panels from points inside it, point i on panel i.

    With `mirror` the image of every panel in y = 0 is added: an image seen from P is the panel seen from P's image."""
    angle, inverse = (np.empty((len(points), len(corners))) for _ in range(2))

    def fill(start):
        rows = slice(start, start+batch)
        a = solid_angle(points[rows], corners)
        k = np.arange(start, min(start+batch, len(points)))
        a[k-start, k] = 2*math.pi                                 # from just inside
        inverse[rows] = inverse_distance(points[rows], corners, normal, a)
        if mirror:
            image = solid_angle(points[rows]*MIRROR, corners)
            a = a+image
            inverse[rows] += inverse_distance(points[rows]*MIRROR, corners, normal, image)
        angle[rows] = a
    starts = range(0, len(points), batch)
    with ThreadPoolExecutor(workers(len(starts))) as pool:
        list(pool.map(fill, starts))
    closed = np.abs(angle.sum(axis=1)-4*math.pi).max()
    if not closed < 1e-6:                                         # rounding on very long panels; a wrong panel gives about 1
        raise ValueError(f"the panels do not close the body, or one is turned inside out: {closed:.2g}")
    return angle, inverse


def naca(x, thickness):
    """Half thickness of a symmetric four-digit section with a closed trailing edge, as in src/section.cpp."""
    return 5*thickness*(.2969*np.sqrt(x)+x*(-.126+x*(-.3516+x*(.2843-.1036*x))))


def rectangular_wing(aspect, thickness, alpha, chordwise, spanwise, *, tip=8, form="stream", whole=False, wake=1000.):
    """A symmetric section of chord 1 at `alpha` degrees, with tips cut off square.

    `chordwise` panels on each side of the section, `spanwise` strips on each half, `tip` panels across the thickness
    of the tip. With `whole` both halves are panelled instead of mirrored, as a check. Returns the
    strips' positions, their edges and their circulation for a stream of speed 1."""
    if chordwise < 2 or spanwise < 1 or tip < 1 or not thickness > 0 or form not in ("stream", "sources"):
        raise ValueError("needs two panels along the chord, one strip, one tip panel and a thickness above 0")
    x = .5*(1+np.cos(np.pi*np.arange(chordwise+1)/chordwise))     # tail to nose
    x[0], x[-1] = 1., 0.
    z = naca(x, thickness)
    z[0] = 0.
    around = np.column_stack([np.r_[x, x[-2::-1]], np.r_[z, -z[-2::-1]]])       # tail, upper side, nose, lower side, tail
    half = np.linspace(0, math.pi/2, spanwise+1)
    edge, middle = aspect/2*np.sin(half), aspect/2*np.sin(.5*(half[1:]+half[:-1]))
    if whole:
        edge, middle = np.r_[-edge[:0:-1], edge], np.r_[-middle[::-1], middle]
    n, strips = 2*chordwise, len(middle)
    corners = []
    for j in range(strips):
        for (xa, za), (xb, zb) in zip(around[:-1], around[1:]):
            corners.append([[xa, edge[j], za], [xa, edge[j+1], za], [xb, edge[j+1], zb], [xb, edge[j], zb]])
    up = -np.cos(np.pi*np.arange(tip+1)/tip)                      # across the tip, short panels at its two sharp edges
    for side in ((1, -1) if whole else (1,)):
        for i in range(chordwise):
            for low, high in zip(up[:-1], up[1:]):
                face = [[x[i], side*edge[-1], z[i]*low], [x[i+1], side*edge[-1], z[i+1]*low],
                        [x[i+1], side*edge[-1], z[i+1]*high], [x[i], side*edge[-1], z[i]*high]]
                corners.append(face[::side])
    corners = np.array(corners)
    centre, normal = panels(corners)
    centre[:n*strips, 1] = np.repeat(middle, n)                   # midway in angle, as the lattice; still on the panel
    a = math.radians(alpha)
    stream = np.array([math.cos(a), 0., math.sin(a)])
    angle, inverse = influence(centre, corners, normal, not whole)
    matrix = -angle                                               # d/dn(1/r) integrates to minus the solid angle
    tail = np.array([[[1., edge[j], 0.], np.array([1., edge[j], 0.])+wake*stream,
                      np.array([1., edge[j+1], 0.])+wake*stream, [1., edge[j+1], 0.]] for j in range(strips)])
    behind = solid_angle(centre, tail)                            # its normal points up
    if not whole:
        behind += solid_angle(centre*MIRROR, tail)
    upper, lower = np.arange(strips)*n, np.arange(strips)*n+n-1
    matrix[:, upper] -= behind
    matrix[:, lower] += behind
    if form == "stream":
        gap = np.zeros(strips)
        right = inverse@(-normal[:, 0]*stream[0])-4*math.pi*centre[:, 2]*stream[2]
    else:                                                         # the jump of U.x between the two tail panels' centres
        gap = (centre[upper]-centre[lower])@stream
        right = inverse@(-normal@stream)+behind@gap
    found = np.linalg.solve(matrix, right)
    return middle, edge, found[upper]-found[lower]+gap


def lift_coefficient(edge, circulation):
    """Far-field lift of strips of a wing of chord 1; the wake lies along the stream, so the span is not foreshortened."""
    return 2*float(np.sum(circulation*np.diff(edge)))/float(edge[-1]-edge[0])


def spheroid_error(rings, flat=1., along="x", mirror=False):
    """Largest error of phi, over the largest phi, on a spheroid of half axes 1, 1 and `flat` (along z).

    Its exact perturbation potential is N/(1-N) times the coordinate along the stream (Lamb, articles 114 and 373)."""
    if rings < 2:
        raise ValueError("needs at least two rings")
    t = np.linspace(0, math.pi, rings+1)
    f = np.linspace(-math.pi/2, math.pi/2, rings+1) if mirror else np.linspace(0, 2*math.pi, 2*rings+1)
    scale = np.array([1., 1., flat])

    def at(i, j):
        return scale*[math.cos(t[i]), math.sin(t[i])*math.cos(f[j]), math.sin(t[i])*math.sin(f[j])]
    corners = np.array([[at(i, j), at(i+1, j), at(i+1, j+1), at(i, j+1)] for i in range(rings) for j in range(len(f)-1)])
    centre, normal = panels(corners)
    angle, inverse = influence(centre, corners, normal, mirror)
    axis = "xyz".index(along)
    phi = np.linalg.solve(-angle, inverse@(-normal[:, axis]))
    if flat == 1:
        share = 1/3
    else:
        e = math.sqrt(1/flat**2-1)
        share = (1+e*e)/e**3*(e-math.atan(e))
        if axis < 2:
            share = .5*(1-share)
    surface = centre/np.linalg.norm(centre/scale, axis=1)[:, None]
    exact = share/(1-share)*surface[:, axis]
    return float(np.abs(phi-exact).max()/np.abs(exact).max())
