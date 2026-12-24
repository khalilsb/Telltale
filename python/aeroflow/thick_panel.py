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
    in_batches(fill, len(points), batch)
    must_close(angle)
    return angle, inverse


def in_batches(fill, count, batch):
    starts = range(0, count, batch)
    with ThreadPoolExecutor(workers(len(starts))) as pool:
        list(pool.map(fill, starts))


def must_close(angle):
    closed = np.abs(angle.sum(axis=1)-4*math.pi).max()
    if not closed < 1e-6:                                         # rounding on very long panels; a wrong panel gives about 1
        raise ValueError(f"the panels do not close the body, or one is turned inside out: {closed:.2g}")


def twisted_influence(points, corners, stream, mirror, batch=32):
    """As `influence` for quadrilaterals whose corners need not lie in one plane. Each stands for the two triangles on
    either side of the line from its first corner to its third, with the normals of both. Returns the solid angles and
    the integral of -n.stream/r over the whole body. The points must lie inside, however little."""
    pieces = []
    for pick in ((0, 1, 2), (0, 2, 3)):
        triangle = corners[:, pick]
        cross = np.cross(triangle[:, 1]-triangle[:, 0], triangle[:, 2]-triangle[:, 0])
        size = np.linalg.norm(cross, axis=1)
        normal = cross/np.where(size > 0, size, 1)[:, None]       # a quadrilateral may end in a point
        pieces.append((triangle, normal, -normal@stream))
    angle, source = np.empty((len(points), len(corners))), np.empty(len(points))

    def fill(start):
        rows = slice(start, start+batch)
        a, s = 0., 0.
        for at in (points[rows], points[rows]*MIRROR) if mirror else (points[rows],):
            for triangle, normal, strength in pieces:
                part = solid_angle(at, triangle)
                a, s = a+part, s+inverse_distance(at, triangle, normal, part)@strength
        angle[rows], source[rows] = a, s
    in_batches(fill, len(points), batch)
    must_close(angle)
    return angle, source


def naca(x, thickness):
    """Half thickness of a symmetric four-digit section with a closed trailing edge, as in src/section.cpp."""
    return 5*thickness*(.2969*np.sqrt(x)+x*(-.126+x*(-.3516+x*(.2843-.1036*x))))


def rectangular_wing(aspect, thickness, alpha, chordwise, spanwise, **options):
    """`tapered_wing` with a chord of 1 and the same section everywhere."""
    return tapered_wing(aspect, 1., (thickness, thickness), alpha, chordwise, spanwise, **options)


def tapered_wing(aspect, taper, thickness, alpha, chordwise, spanwise, *, tip=8, form="stream", whole=False, wake=1000., wake_angle=None):
    """A wing with symmetric sections at `alpha` degrees, with tips cut off square.

    The chord falls linearly from 1 at the root to `taper` at the tip about a straight quarter-chord line, and
    thickness / chord varies linearly between the two values of `thickness`, root and tip. `chordwise` panels on each
    side of the section, `spanwise` strips on each half, `tip` panels across the thickness of the tip. With `whole`
    both halves are panelled instead of mirrored, as a check. The wake lies along the stream, or `wake_angle` degrees above
    the chord line. Returns the strips' positions, their edges and their
    circulation for a stream of speed 1.

    Where the thickness varies the panels are twisted. They are then cut into triangles, the lower side and the other half
    as mirror images, so that the two tail panels of a strip still have their centres at the same x."""
    if (chordwise < 2 or spanwise < 1 or tip < 1 or not min(thickness) > 0 or not 0 < taper <= 1
            or form not in ("stream", "sources")):
        raise ValueError("needs two panels along the chord, one strip, one tip panel, a thickness above 0 and a taper from 0 to 1")
    semispan = aspect*(1+taper)/4
    x = .5*(1+np.cos(np.pi*np.arange(chordwise+1)/chordwise))     # tail to nose
    x[0], x[-1] = 1., 0.
    half = np.linspace(0, math.pi/2, spanwise+1)
    edge, middle = semispan*np.sin(half), semispan*np.sin(.5*(half[1:]+half[:-1]))
    if whole:
        edge, middle = np.r_[-edge[:0:-1], edge], np.r_[-middle[::-1], middle]
    n, strips = 2*chordwise, len(middle)

    def section(y):
        """Upper side from tail to nose, at its place on the wing."""
        out = np.abs(y)/semispan
        c = 1+out*(taper-1)
        z = c*naca(x, thickness[0]+out*(thickness[1]-thickness[0]))
        z[0] = 0.
        return .25*(1-c)+c*x, z
    around = []                                                   # tail, upper side, nose, lower side, tail
    for y in edge:
        along, z = section(y)
        around.append(np.column_stack([np.r_[along, along[-2::-1]], np.r_[z, -z[-2::-1]]]))
    flat = taper == 1 and thickness[0] == thickness[1]
    corners = []
    for j in range(strips):
        for k in range(n):
            (xa, za), (xb, zb) = around[j][k], around[j][k+1]
            (xd, zd), (xc, zc) = around[j+1][k], around[j+1][k+1]
            panel = [[xa, edge[j], za], [xd, edge[j+1], zd], [xc, edge[j+1], zc], [xb, edge[j], zb]]
            turned = not flat and (k >= chordwise) != (middle[j] < 0)       # cut from the inner tail to the outer nose
            corners.append(panel[1:]+panel[:1] if turned else panel)
    x, z = section(edge[-1])
    up = -np.cos(np.pi*np.arange(tip+1)/tip)                      # across the tip, short panels at its two sharp edges
    for side in ((1, -1) if whole else (1,)):
        for i in range(chordwise):
            for low, high in zip(up[:-1], up[1:]):
                face = [[x[i], side*edge[-1], z[i]*low], [x[i+1], side*edge[-1], z[i+1]*low],
                        [x[i+1], side*edge[-1], z[i+1]*high], [x[i], side*edge[-1], z[i]*high]]
                corners.append(face[::side])
    corners = np.array(corners)
    centre, normal = panels(corners)
    if flat:
        centre[:n*strips, 1] = np.repeat(middle, n)               # midway in angle, as the lattice; still on the panel
    else:
        for j in range(strips):                                   # half-way along the chord, on one of the triangles
            inner, outer = (around[j], around[j+1]) if middle[j] > 0 else (around[j+1], around[j])
            f = abs(middle[j]-edge[j if middle[j] > 0 else j+1])/(edge[j+1]-edge[j])
            for k in range(chordwise):
                (a, d), (b, c) = inner[k:k+2], outer[k:k+2]
                at = a+f*(b-a)+.5*(c-b) if f >= .5 else a+.5*(d-a)+f*(c-d)
                centre[j*n+k] = at[0], middle[j], at[1]
                centre[j*n+n-1-k] = at[0], middle[j], -at[1]
        diagonals = corners[:, 2:]-corners[:, :2]
        size = np.linalg.norm(np.cross(diagonals[:, 0], diagonals[:, 1]), axis=1)/np.linalg.norm(diagonals, axis=2).max(axis=1)
        centre -= 1e-7*size[:, None]*normal
    a = math.radians(alpha)
    stream = np.array([math.cos(a), 0., math.sin(a)])
    blown = stream*[1., 0., 0.] if form == "stream" else stream   # the part of the stream left to the sources
    if flat:
        angle, inverse = influence(centre, corners, normal, not whole)
        source = inverse@(-normal[:, 0]*stream[0]) if form == "stream" else inverse@(-normal@stream)
    else:
        angle, source = twisted_influence(centre, corners, blown, not whole)
    matrix = -angle                                               # d/dn(1/r) integrates to minus the solid angle
    ends = np.array([[section[0, 0], y, 0.] for section, y in zip(around, edge)])
    a = a if wake_angle is None else math.radians(wake_angle)
    along = wake*np.array([math.cos(a), 0., math.sin(a)])
    tail = np.array([[a, a+along, b+along, b] for a, b in zip(ends[:-1], ends[1:])])
    behind = solid_angle(centre, tail)                            # its normal points up
    if not whole:
        behind += solid_angle(centre*MIRROR, tail)
    upper, lower = np.arange(strips)*n, np.arange(strips)*n+n-1
    matrix[:, upper] -= behind
    matrix[:, lower] += behind
    if form == "stream":
        gap = np.zeros(strips)
        right = source-4*math.pi*centre[:, 2]*stream[2]
    else:                                                         # the jump of U.x between the two tail panels' centres
        gap = (centre[upper]-centre[lower])@stream
        right = source+behind@gap
    found = np.linalg.solve(matrix, right)
    return middle, edge, found[upper]-found[lower]+gap


def lofted_section(y, semispan, sweep=0., twist=0., dihedral=0., taper=1., thinning=1.):
    """Leading edge (x, z), chord vector and thickness vector at y >= 0 of a wing of root chord 1.

    The quarter-chord line is swept back by `sweep` degrees and rises by `dihedral` degrees. The tip section is turned nose up by
    `twist` degrees about its quarter chord, and straight lines join it to the root section. A section in between is then
    the same section, turned less and shorter by a hair: the cosine of a part of the twist. The tip chord is `taper`, and the tip's
    thickness / chord is `thinning` times the root's: the thickness vector carries both, over the root's thickness."""
    y = np.asarray(y, float)[..., None]
    turned, part = math.radians(twist), y/semispan
    end = taper*np.array([math.cos(turned), -math.sin(turned)])
    chord = (1-part)*[1., 0.]+part*end
    up = (1-part)*[0., 1.]+part*thinning*np.array([-end[1], end[0]])
    quarter = np.array([.25, 0.])+y*[math.tan(math.radians(sweep)), math.tan(math.radians(dihedral))]
    return quarter-.25*chord, chord, up


def lofted_wing(aspect, thickness, alpha, chordwise, spanwise, *, sweep=0., twist=0., dihedral=0., taper=1., thinning=1., tip=8, wake=1000.,
                wake_angle=None, root=False):
    """A wing of `lofted_section`, with symmetric sections, `thickness` at the root, and tips cut off along the stream.

    As `tapered_wing`, but every panel is cut into two triangles. The wake leaves the edge along the stream, or `wake_angle` degrees
    above the root's chord line. The centres of the two tail panels of a strip no longer share x, so the potential of the
    stream between them is added to the jump.

    With dihedral, U_z z would vary along a strip, and a panel's one value would lose that. So the unknown is psi = phi + F, with F the part of
    the stream square to the plane of each half: F = U_z cos(d) (z cos(d) - |y| sin(d)) for the dihedral d, constant along the span.
    Its slope turns at y = 0, inside the wing, and Green's identity then has one more known term: sources over the root section.

    The strips narrow towards the tip, and with `root` also towards the root, where sweep, twist and dihedral fold the wing."""
    if chordwise < 2 or spanwise < 1 or tip < 1 or not thickness > 0 or not aspect > 0 or max(map(abs, (sweep, twist, dihedral))) >= 60 or not 0 < taper <= 1 or not thinning > 0:
        raise ValueError("needs two panels along the chord, one strip, one tip panel, thicknesses above 0, a taper from 0 to 1 and angles below 60 degrees")
    semispan = aspect*(1+taper)/4
    along = .5*(1+np.cos(np.pi*np.arange(chordwise+1)/chordwise))  # tail to nose
    along[0], along[-1] = 1., 0.
    half = np.linspace(0, math.pi if root else math.pi/2, spanwise+1)
    edge, middle = ((semispan*.5*(1-np.cos(f)) if root else semispan*np.sin(f)) for f in (half, .5*(half[1:]+half[:-1])))
    height = naca(along, thickness)
    height[0] = 0.
    lead, chord, up = lofted_section(edge, semispan, sweep, twist, dihedral, taper, thinning)

    def side(sign):                                               # points (strip edge, along the chord, xyz)
        xz = lead[:, None]+along[None, :, None]*chord[:, None]+sign*height[None, :, None]*up[:, None]
        return np.stack([xz[..., 0], np.broadcast_to(edge[:, None], xz.shape[:2]), xz[..., 1]], axis=-1)
    upper, lower = side(1), side(-1)

    def panels_of(p):                                             # inner tail, outer tail, outer nose, inner nose
        return np.stack([p[:-1, :-1], p[1:, :-1], p[1:, 1:], p[:-1, 1:]], axis=2)
    top, bottom = panels_of(upper), panels_of(lower)
    part = ((middle-edge[:-1])/np.diff(edge))[:, None, None]

    def centres(q):                                               # on the triangle of the strip's middle, half-way along the chord
        a, b, c, d = (q[:, :, k] for k in range(4))
        return np.where(part >= .5, a+part*(b-a)+.5*(c-b), a+.5*(d-a)+part*(c-d))
    mean, thick = .5*(upper[-1]+lower[-1]), .5*(upper[-1]-lower[-1])
    levels = -np.cos(np.pi*np.arange(tip+1)/tip)
    face = mean[:, None]+levels[None, :, None]*thick[:, None]
    end = np.stack([face[:-1, :-1], face[1:, :-1], face[1:, 1:], face[:-1, 1:]], axis=2).reshape(-1, 4, 3)
    corners = np.concatenate([top.reshape(-1, 4, 3), bottom[:, :, [0, 3, 2, 1]].reshape(-1, 4, 3), end])
    centre, normal = panels(corners)
    sides = 2*chordwise*spanwise
    centre[:sides] = np.concatenate([centres(top).reshape(-1, 3), centres(bottom).reshape(-1, 3)])
    diagonals = corners[:, 2:]-corners[:, :2]
    size = np.linalg.norm(np.cross(diagonals[:, 0], diagonals[:, 1]), axis=1)/np.linalg.norm(diagonals, axis=2).max(axis=1)
    centre -= 1e-7*size[:, None]*normal
    a = math.radians(alpha)
    stream = np.array([math.cos(a), 0., math.sin(a)])
    d = math.radians(dihedral)
    moved = stream[2]*math.cos(d)*np.array([0., -math.sin(d), math.cos(d)])      # the slope of F at y > 0
    blown = stream-moved
    matrix, right = twisted_influence(centre, corners, blown, True)
    np.negative(matrix, out=matrix)
    right -= 4*math.pi*centre@moved
    if dihedral:
        cut = np.stack([lower[0, :-1], lower[0, 1:], upper[0, 1:], upper[0, :-1]], axis=1)
        across = np.tile([0., 1., 0.], (len(cut), 1))
        right -= 2*moved[1]*inverse_distance(centre, cut, across, solid_angle(centre, cut)).sum(axis=1)
    a = a if wake_angle is None else math.radians(wake_angle)
    ends, away = upper[:, 0], wake*np.array([math.cos(a), 0., math.sin(a)])
    tail = np.stack([ends[:-1], ends[:-1]+away, ends[1:]+away, ends[1:]], axis=1)
    behind = solid_angle(centre, tail)+solid_angle(centre*MIRROR, tail)
    above = np.arange(spanwise)*chordwise
    below = above+chordwise*spanwise
    gap = (centre[above]-centre[below])@blown
    matrix[:, above] -= behind
    matrix[:, below] += behind
    found = np.linalg.solve(matrix, right+behind@gap)
    return middle, edge, found[above]-found[below]+gap


def lift_coefficient(edge, circulation, taper=1.):
    """Far-field lift of strips of a wing of root chord 1; the wake lies along the stream, so the span is not foreshortened."""
    return 2*float(np.sum(circulation*np.diff(edge)))/(float(edge[-1]-edge[0])*(1+taper)/2)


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
