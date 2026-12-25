"""Surface meshes of a wing: read and write STL, look for faults, find the trailing edge, cut sections.

x points downstream, y to the right tip and z up. The plane of symmetry is y = 0. A mesh is the right half of the wing, open or closed at that
plane, or a whole wing whose triangles do not cross it. Normals point out of the wing.
"""
from dataclasses import dataclass
import math
from pathlib import Path

import numpy as np

from .thick_panel import lofted_section, naca

SHARP = 60.                                                       # degrees inside the wing: a trailing edge is sharper
STRETCHED = 1000.                                                 # longest side over the height on it
TINY = 1e-5                                                       # longest side over the size of the mesh
DEEPEST = .7                                                      # where the sheet may start at the latest, as in prototypes/amrex-wing
STATIONS = 65                                                     # sections of a prepared wing, root to tip


class MeshError(ValueError):
    pass


@dataclass
class SurfaceMesh:
    points: np.ndarray                                            # (n, 3)
    faces: np.ndarray                                             # (m, 3), counter-clockwise seen from outside
    part: np.ndarray                                              # (m,), an index into `names`
    names: tuple = ("wing",)

    @property
    def corners(self):
        return self.points[self.faces]

    @property
    def size(self):
        return float(np.linalg.norm(np.ptp(self.points, axis=0)))

    def volume(self):
        """Inside the surface. An open end on y = 0 takes nothing away, because the pyramids stand on the origin."""
        a, b, c = np.moveaxis(self.corners, 1, 0)
        return float(np.einsum("ij,ij", a, np.cross(b, c)))/6


@dataclass
class Fault:
    kind: str                                                     # hole, overlap, flipped normal, tiny panel, stretched panel, missing trailing edge
    part: str
    count: int
    where: tuple                                                  # a point of the first one

    def __str__(self):
        return f"{self.part}: {self.kind}, {self.count} found, the first at ({', '.join(f'{v:.4g}' for v in self.where)})"


# Files

def merged(corners, part, names, tolerance=2e-7):
    """A mesh from triangles that do not share their points: those closer than `tolerance` times its size become one. The default is a little
    more than the rounding of 32-bit numbers. Near a sharp tail the two sides of a fine mesh are only about ten times further apart."""
    points, index = np.unique(corners.reshape(-1, 3), axis=0, return_inverse=True)
    index = index.reshape(-1)
    near = tolerance*max(float(np.linalg.norm(np.ptp(points, axis=0))), 1e-300)
    # Two near points can fall into two cells in one of the four grids for each direction, so in at least one grid they share a cell.
    pairs = []
    for shift in (0, .25, .5, .75):
        cell = np.unique(np.floor(points/(4*near)+shift).astype(np.int64), axis=0, return_inverse=True)[1].reshape(-1)
        order = np.argsort(cell, kind="stable")
        for step in range(1, int(np.bincount(cell).max())):
            a, b = order[:-step], order[step:]
            same = cell[a] == cell[b]
            a, b = a[same], b[same]
            pairs.append(np.stack([a, b], 1)[np.linalg.norm(points[a]-points[b], axis=1) <= near])
    label = lowest(np.concatenate(pairs) if pairs else np.zeros((0, 2), int), len(points))
    kept, label = np.unique(label, return_inverse=True)
    return SurfaceMesh(points[kept], label.reshape(-1)[index].reshape(-1, 3), np.asarray(part), tuple(names))


def lowest(pairs, count):
    """For each of `count` things the lowest one that it is joined to by pairs, directly or through others."""
    label = np.arange(count)
    while True:
        before = label.copy()
        least = np.minimum(label[pairs[:, 0]], label[pairs[:, 1]])
        np.minimum.at(label, pairs[:, 0], least)
        np.minimum.at(label, pairs[:, 1], least)
        label = label[label]
        if np.array_equal(label, before):
            return label


def read_stl(path):
    """Binary or text. A text file can hold several named solids, which become the parts."""
    data = Path(path).read_bytes()
    count = int.from_bytes(data[80:84], "little") if len(data) >= 84 else -1
    if count >= 0 and len(data) == 84+50*count:
        record = np.dtype([("normal", "<f4", 3), ("corners", "<f4", (3, 3)), ("extra", "<u2")])
        corners = np.frombuffer(data, record, count, 84)["corners"].astype(float)
        part, names = np.zeros(count, int), ["wing"]
    else:
        corners, part, names = [], [], []
        for line in data.decode("utf-8", "replace").splitlines():
            words = line.split()
            if not words:
                continue
            if words[0].lower() == "solid":
                names.append(" ".join(words[1:]) or f"part {len(names)+1}")
            elif words[0].lower() == "vertex":
                try:
                    corners.append([float(v) for v in words[1:4]])
                except ValueError:
                    raise MeshError(f"{path}: not a number in '{line.strip()}'") from None
                if len(corners)%3 == 0:
                    part.append(len(names)-1)
        if not names or not corners or len(corners)%3 or any(len(c) != 3 for c in corners):
            raise MeshError(f"{path}: not an STL file")
        corners = np.array(corners).reshape(-1, 3, 3)
    if not len(corners) or not np.isfinite(corners).all():
        raise MeshError(f"{path}: no triangles, or coordinates that are not finite")
    return merged(corners, part, names)


def write_stl(path, mesh, text=False):
    """Binary files hold 32-bit numbers and no names; text files keep both the digits and the parts."""
    corners = mesh.corners
    normal = np.cross(corners[:, 1]-corners[:, 0], corners[:, 2]-corners[:, 0])
    normal /= np.maximum(np.linalg.norm(normal, axis=1), 1e-300)[:, None]
    if not text:
        out = np.zeros(len(corners), np.dtype([("normal", "<f4", 3), ("corners", "<f4", (3, 3)), ("extra", "<u2")]))
        out["normal"], out["corners"] = normal, corners
        Path(path).write_bytes(b"Telltale".ljust(80)+len(corners).to_bytes(4, "little")+out.tobytes())
        return
    lines = []
    for k, name in enumerate(mesh.names):
        lines.append(f"solid {name}")
        for n, triangle in zip(normal[mesh.part == k], corners[mesh.part == k]):
            lines.append(f"facet normal {n[0]:.9g} {n[1]:.9g} {n[2]:.9g}\nouter loop")
            lines += [f"vertex {p[0]:.17g} {p[1]:.17g} {p[2]:.17g}" for p in triangle]
            lines.append("endloop\nendfacet")
        lines.append(f"endsolid {name}")
    Path(path).write_text("\n".join(lines)+"\n", encoding="utf-8", newline="\n")


# A wing made here

def wing_mesh(aspect, thickness, chordwise=96, strips=40, *, taper=1., thinning=1., **angles):
    """The right half of a wing of `lofted_section` with a root chord of 1, open at the root and with a flat tip.

    `chordwise` panels along each side of the section, close together at nose and tail, and `strips` along the half span. Every panel is
    cut into two triangles."""
    semispan = aspect*(1+taper)/4
    around = 2*chordwise                                          # points of a section: tail, upper side, nose, lower side
    y = np.linspace(0, semispan, strips+1)
    points = surface_points(np.repeat(np.arange(around)*math.pi/chordwise, strips+1), np.tile(y, around), semispan, thickness, taper=taper, thinning=thinning, **angles)

    def at(k, j):
        return (k%around)*(strips+1)+j
    k, j = (v.reshape(-1) for v in np.meshgrid(np.arange(around), np.arange(strips), indexing="ij"))
    a, b, c, d = at(k, j), at(k, j+1), at(k+1, j+1), at(k+1, j)   # inner tail, outer tail, outer nose, inner nose on the upper side
    faces = [np.stack([a, b, c], 1), np.stack([a, c, d], 1), tip_faces(at(np.arange(around), strips))]
    faces = np.concatenate(faces)
    return SurfaceMesh(points, faces, np.zeros(len(faces), int))


def surface_points(angle, y, semispan, thickness, **shape):
    """Points of the wing at `angle` around the section: 0 at the tail, pi at the nose and on to 2 pi along the lower side."""
    along = .5*(1+np.cos(angle))
    height = np.where(angle > math.pi, -1, 1)*naca(along, thickness)
    height[np.isclose(along, 1, atol=1e-15)] = 0.
    lead, chord, up = lofted_section(y, semispan, **shape)
    xz = lead+along[:, None]*chord+height[:, None]*up
    return np.column_stack([xz[:, 0], y, xz[:, 1]])


def tip_faces(ring):
    """Close a flat tip. `ring` goes from the tail along the upper side to the nose and back along the lower one."""
    n = len(ring)
    upper, lower = ring[:n//2+1], np.r_[ring[0], ring[:n//2-1:-1]]
    faces = []
    for i in range(n//2):
        for face in ((upper[i], lower[i], lower[i+1]), (upper[i], lower[i+1], upper[i+1])):
            if len(set(face)) == 3:
                faces.append(face)
    return np.array(faces)


# The mesh as edges

def edges(mesh):
    """Every edge once: its two points, the number of its triangles, and its first two triangles with True where the triangle runs from the lower
    point to the higher one."""
    f = mesh.faces
    ends = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    face = np.tile(np.arange(len(f)), 3)
    forward = ends[:, 0] < ends[:, 1]
    unique, index = np.unique(np.sort(ends, axis=1), axis=0, return_inverse=True)
    order = np.argsort(index.reshape(-1), kind="stable")
    count = np.bincount(index.reshape(-1), minlength=len(unique))
    first = np.r_[0, np.cumsum(count)[:-1]]
    second = np.minimum(first+1, len(order)-1)
    pick = np.stack([order[first], order[second]], axis=1)
    return unique, count, face[pick], forward[pick]


def normals(mesh):
    a, b, c = np.moveaxis(mesh.corners, 1, 0)
    n = np.cross(b-a, c-a)
    return n/np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]


def right_half(mesh):
    """The triangles at y > 0, without a lid on the plane of symmetry, whose points are put on it exactly."""
    points, near = mesh.points.copy(), 1e-6*mesh.size
    points[np.abs(points[:, 1]) < near, 1] = 0.
    y = points[mesh.faces, 1]
    if ((y.min(axis=1) < 0) & (y.max(axis=1) > 0)).any():
        raise MeshError("triangles cross the plane of symmetry y = 0; the mesh needs edges along it")
    keep = y.max(axis=1) > 0
    if not keep.any():
        raise MeshError("no wing at y > 0")
    used, faces = np.unique(mesh.faces[keep], return_inverse=True)
    return SurfaceMesh(points[used], faces.reshape(-1, 3), mesh.part[keep], mesh.names)


def must_mirror(mesh, half):
    """A whole wing needs two halves alike: the sections of the left one lie on those of the right one, but for what the flat triangles take off
    a round nose, which differs when the halves are cut into other triangles."""
    if mesh.points[:, 1].min() > -1e-6*mesh.size:
        return
    left = right_half(SurfaceMesh(mesh.points*[1, -1, 1], mesh.faces[:, ::-1], mesh.part, mesh.names))
    tip = half.points[:, 1].max()
    if abs(left.points[:, 1].max()/tip-1) > 1e-3:
        raise MeshError("the two halves of the wing are not mirror images: one is longer")
    for y in np.array([.013, .27, .51, .77, .97])*tip:
        a, b = section(half, y), section(left, y)
        if max(apart(a, b).max(), apart(b, a).max()) > 2e-3*np.ptp(a[:, 0])+max(flatness(a), flatness(b)):
            raise MeshError(f"the two halves of the wing are not mirror images: their sections at y = {y:.4g} differ")


# Faults

def flipped(mesh, table):
    """Triangles whose normal points the other way than that of the rest: neighbours must run along their shared edge in opposite directions."""
    ends, count, face, forward = table
    pair = count == 2
    neighbours = [[] for _ in range(len(mesh.faces))]
    for (a, b), same in zip(face[pair].tolist(), (forward[pair, 0] == forward[pair, 1]).tolist()):
        neighbours[a].append((b, same))
        neighbours[b].append((a, same))
    turned = np.zeros(len(mesh.faces), int)                       # 1 as the first of its body, -1 the other way
    a, b, c = np.moveaxis(mesh.corners-mesh.points.mean(axis=0)*[1, 0, 1], 1, 0)      # with a hole the volume depends on the origin
    pyramid = np.einsum("ij,ij->i", a, np.cross(b, c))
    for seed in range(len(turned)):
        if turned[seed]:
            continue
        turned[seed], body, at = 1, [seed], 0
        while at < len(body):
            here = body[at]
            at += 1
            for other, same in neighbours[here]:
                if not turned[other]:
                    turned[other] = -turned[here] if same else turned[here]
                    body.append(other)
        if pyramid[body]@turned[body] < 0:                        # the body's volume, all normals as the first one's
            turned[body] *= -1
    return np.flatnonzero(turned < 0)


def overlaps(mesh):
    """Pairs of triangles that cut through each other or lie on each other. Those that share a point are made smaller by a thousandth first, so that
    neighbours do not touch."""
    t, faces = mesh.corners, mesh.faces
    middle = t.mean(axis=1, keepdims=True)
    smaller = middle+(1-1e-3)*(t-middle)
    low, high = t.min(axis=1), t.max(axis=1)
    best = None
    for axis in range(3):                                         # sweep along the axis with the fewest pairs
        order = np.argsort(low[:, axis])
        last = np.searchsorted(low[order, axis], high[order, axis], "right")
        total = int((last-np.arange(len(t))-1).sum())
        if best is None or total < best[0]:
            best = total, order, last
    _, order, last = best
    found, start = [], 0
    counts = np.maximum(last-np.arange(len(t))-1, 0)
    sums = np.cumsum(counts)
    while start < len(t):
        stop = max(start+1, int(np.searchsorted(sums, (sums[start-1] if start else 0)+4_000_000, "right")))
        n = counts[start:stop]
        i = np.repeat(np.arange(start, stop), n)
        j = i+1+np.arange(len(i))-np.repeat(np.cumsum(n)-n, n)
        i, j = order[i], order[j]
        near = np.ones(len(i), bool)
        for axis in range(3):
            near[near] = (low[i[near], axis] <= high[j[near], axis]) & (low[j[near], axis] <= high[i[near], axis])
        i, j = i[near], j[near]
        joined = (faces[i][:, :, None] == faces[j][:, None]).any(axis=(1, 2))
        hit = np.zeros(len(i), bool)
        for which, shape in ((joined, smaller), (~joined, t)):
            hit[which] = meet(shape[i[which]], shape[j[which]])
        found.append(np.stack([i[hit], j[hit]], axis=1))
        start = stop
    return np.concatenate(found) if found else np.zeros((0, 2), int)


def meet(p, q):
    """Whether triangles p[i] and q[i] share a point."""
    def plane(t):
        n = np.cross(t[:, 1]-t[:, 0], t[:, 2]-t[:, 0])
        return n/np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    np_, nq = plane(p), plane(q)
    dq = np.einsum("ikj,ij->ik", q-p[:, :1], np_)                 # heights of q's corners over p's plane, and the reverse
    dp = np.einsum("ikj,ij->ik", p-q[:, :1], nq)
    size = np.maximum(np.ptp(p, axis=1).max(axis=1), np.ptp(q, axis=1).max(axis=1))
    flat = np.minimum(np.abs(dq).max(axis=1), np.abs(dp).max(axis=1)) < 1e-6*size
    hit = np.zeros(len(p), bool)

    def inside(at, t, n):                                         # points on the plane of t
        ok = np.ones(len(at), bool)
        for k in range(3):
            ok &= np.einsum("ij,ij->i", np.cross(t[:, (k+1)%3]-t[:, k], at-t[:, k]), n) >= 0
        return ok
    for a, b, n, d in ((q, p, np_, dq), (p, q, nq, dp)):          # a side of a through b
        for k in range(3):
            u, v = d[:, k], d[:, (k+1)%3]
            cross = ~flat & (u*v <= 0) & (u != v)
            at = a[cross, k]+(u[cross]/(u[cross]-v[cross]))[:, None]*(a[cross, (k+1)%3]-a[cross, k])
            hit[cross] |= inside(at, b[cross], n[cross])
    if flat.any():                                                # in one plane: apart if some side of one has the other beyond it
        a, b, n = p[flat], q[flat], np_[flat]
        apart = np.zeros(len(a), bool)
        for t in (a, b):
            for k in range(3):
                axis = np.cross(n, t[:, (k+1)%3]-t[:, k])
                u, v = np.einsum("ikj,ij->ik", a, axis), np.einsum("ikj,ij->ik", b, axis)
                apart |= (u.max(axis=1) < v.min(axis=1)) | (v.max(axis=1) < u.min(axis=1))
        hit[flat] = ~apart
    return hit


def check(mesh, wing=True):
    """The faults of a mesh, part by part. With `wing` it must have a sharp trailing edge from the plane of symmetry to the tip."""
    faults, centre = [], mesh.corners.mean(axis=1)

    def add(kind, triangles):
        triangles = np.unique(triangles)
        for k, name in enumerate(mesh.names):
            here = triangles[mesh.part[triangles] == k]
            if len(here):
                faults.append(Fault(kind, name, len(here), tuple(float(v) for v in centre[here[0]])))
    table = ends, count, face, _ = edges(mesh)
    on_plane = np.abs(mesh.points[ends, 1]).max(axis=1) < 1e-6*mesh.size
    add("hole", face[(count == 1) & ~on_plane, 0])
    add("overlap", np.r_[face[count > 2].reshape(-1), overlaps(mesh).reshape(-1)].astype(int))
    add("flipped normal", flipped(mesh, table))
    c = mesh.corners
    longest = np.linalg.norm(c-np.roll(c, 1, axis=1), axis=2).max(axis=1)
    height = np.linalg.norm(np.cross(c[:, 1]-c[:, 0], c[:, 2]-c[:, 0]), axis=1)/np.maximum(longest, 1e-300)
    tiny = longest < TINY*mesh.size
    add("tiny panel", np.flatnonzero(tiny))
    add("stretched panel", np.flatnonzero(~tiny & (longest > STRETCHED*height)))
    if wing:
        try:
            trailing_edge(right_half(mesh))
        except MeshError as error:
            faults.append(Fault(f"missing trailing edge ({error})", ", ".join(mesh.names), 1, tuple(float(v) for v in mesh.points[mesh.points[:, 0].argmax()])))
    return faults


# The wing

def trailing_edge(half):
    """Points of the sharp edge from the root to the tip."""
    ends, count, face, forward = edges(half)
    pair = np.flatnonzero((count == 2) & (forward[:, 0] != forward[:, 1]))
    n = normals(half)
    first, second = n[face[pair, 0]], n[face[pair, 1]]
    beyond = half.corners[face[pair, 1]].mean(axis=1)-half.points[ends[pair, 0]]
    convex = np.einsum("ij,ij->i", first, beyond) < 0
    sharp = ends[pair[convex & (np.einsum("ij,ij->i", first, second) < -math.cos(math.radians(SHARP)))]]
    if not len(sharp):
        raise MeshError(f"no edge is sharper than {SHARP:g} degrees")
    links = {}
    for a, b in sharp.tolist():
        links.setdefault(a, []).append(b)
        links.setdefault(b, []).append(a)
    if max(map(len, links.values())) > 2:
        raise MeshError("the sharp edges meet in a branch")
    chains, seen = [], set()
    for start in sorted(links, key=lambda p: half.points[p, 1]):
        if start in seen or len(links[start]) != 1:
            continue
        chain, before = [start], None
        while True:
            onward = [p for p in links[chain[-1]] if p != before]
            if not onward:
                break
            before = chain[-1]
            chain.append(onward[0])
        seen.update(chain)
        chains.append(half.points[chain])
    if not chains:
        raise MeshError("the sharp edges form a ring")
    tip, near = half.points[:, 1].max(), 1e-5*half.size
    # A nose can be sharp too, all along or in part: the edge from root to tip counts, and of two the one further back.
    edge = max(chains, key=lambda c: (c[0, 1] <= near and c[-1, 1] >= tip-near, c[:, 0].mean()))
    if edge[0, 1] > near or edge[-1, 1] < tip-near:
        raise MeshError(f"the sharp edge runs from y = {edge[0, 1]:.4g} to {edge[-1, 1]:.4g}, and the wing from 0 to {tip:.4g}")
    return edge


def section(half, y, tail=None, table=None):
    """The closed curve (x, z) in which the plane at `y` cuts the wing, from the trailing edge along the upper side and back.

    `tail` is the edge's place (x, z) there, by default the last point downstream, and `table` is `edges(half)`, to save time over many cuts."""
    ends, count, face, _ = edges(half) if table is None else table
    above = half.points[:, 1] >= y                                # so that a point on the plane belongs to one side
    cut = np.flatnonzero(above[ends[:, 0]] != above[ends[:, 1]])
    if not len(cut):
        raise MeshError(f"no section at y = {y:g}")
    if (count[cut] != 2).any():
        raise MeshError(f"the section at y = {y:g} is not closed")
    a, b = half.points[ends[cut, 0]], half.points[ends[cut, 1]]
    at = a+((y-a[:, 1])/(b[:, 1]-a[:, 1]))[:, None]*(b-a)
    of = {}
    for k, pair in enumerate(face[cut].tolist()):
        for f in pair:
            of.setdefault(f, []).append(k)
    start = int(at[:, 0].argmax() if tail is None else np.hypot(at[:, 0]-tail[0], at[:, 2]-tail[1]).argmin())
    loop, here, through = [start], start, face[cut[start], 0]
    while True:
        here = next(k for k in of[through] if k != here)
        if here == start:
            break
        loop.append(here)
        through = next(f for f in face[cut[here]] if f != through)
    curve = at[loop][:, [0, 2]]
    x, z = np.r_[curve, curve[:1]].T
    if (x[:-1]*z[1:]-x[1:]*z[:-1]).sum() < 0:                     # tail, upper side, nose, lower side turns to the left in (x, z)
        curve = np.r_[curve[:1], curve[:0:-1]]
    return curve


def flatness(curve):
    """About how far the straight pieces of a section lie inside the round shape they stand for: an arc of length s that turns by an angle t is
    s t / 8 high. Twice that is allowed, for pieces of unequal length. The tail, the first point, is a true corner."""
    piece = np.roll(curve, -1, axis=0)-curve
    long = np.linalg.norm(piece, axis=1)
    piece, long = piece[long > 1e-9*long.sum()], long[long > 1e-9*long.sum()]
    turn = np.arctan2(piece[:-1, 0]*piece[1:, 1]-piece[:-1, 1]*piece[1:, 0], (piece[:-1]*piece[1:]).sum(axis=1))
    return float((np.abs(turn)*np.maximum(long[:-1], long[1:])).max()/4)


def apart(points, curve):
    """Distance of each point from a closed curve of straight pieces."""
    d = np.roll(curve, -1, axis=0)-curve
    t = np.clip(((points[:, None]-curve)*d).sum(2)/np.maximum((d*d).sum(1), 1e-300), 0, 1)
    return np.linalg.norm(points[:, None]-curve-t[:, :, None]*d, axis=2).min(axis=1)


@dataclass
class Wing:
    """What the cut-cell program needs to know, with a root chord of 1 and the root's trailing edge at x = 1, z = 0."""
    mesh: SurfaceMesh                                             # the right half; its z is over the plane through the edge along x
    tip: float
    lean: float                                                   # of the trailing edge along x and z, per unit of span
    rise: float
    area: float                                                   # of the half wing's plan
    sheet: float                                                  # x at the root where the vortex sheet can start
    stations: np.ndarray                                          # y, chord vector (x, z) from nose to tail, slopes of the two sides at the tail, focus of the nose (x, z) from the tail, its axis as an angle


def two_sides(curve):
    """Chord vector of a section, and its two sides as (along, height) over the chord, from the tail to the nose, heights up to down."""
    tail = curve[0]
    far = np.linalg.norm(curve-tail, axis=1)
    nose = int(far.argmax())
    e = tail-curve[nose]
    q = e@e
    d = curve-tail
    local = np.column_stack([1+d@e/q, (d[:, 1]*e[0]-d[:, 0]*e[1])/q])
    return e, local[:nose+1], np.r_[local[:1], local[:nose-1:-1]]


def tail_slope(side, sign):
    """Slope of one side at the tail, away from the chord line, with `sign` 1 for the upper side and -1 for the lower: a parabola through the edge
    and the points within 5% of the chord, or a line if there are fewer than three. On a cambered section one of the two can be below 0."""
    ahead, height = 1-side[1:, 0], sign*side[1:, 1]
    near = np.flatnonzero((ahead > 1e-9) & (ahead < .05))
    if len(near) < 3:
        first = np.flatnonzero(ahead > 1e-9)[0]
        return float(height[first]/ahead[first])
    # All heights count alike. The points next to the edge are the least certain in slope, by rounding in the file.
    d = ahead[near]
    return float(np.linalg.lstsq(np.column_stack([d, d*d]), height[near], rcond=None)[0][0])


def nose_focus(curve):
    """Focus of the round nose of a section, as a vector from the tail, and the angle of the nose's axis, which points into the wing, to the x axis.

    The points near the nose are fitted by x = x0 + w^2 / 2R + c |w|^3, with w across the axis from the vertex. The focus lies R / 2 behind the vertex. The
    axis is the one that fits best, if there are nine points or more, or else the chord line. The cubic is there because the thickness of common sections
    is not a parabola. If the radius found is not within a factor of two of t^2 / 2x at 5% of the chord, with t the half thickness, that one is taken."""
    e, upper, lower = two_sides(curve)
    size = float(np.linalg.norm(e))
    up = np.array([-e[1], e[0]])
    points = np.concatenate([upper[::-1], lower[::-1][1:]])
    points = points[points[:, 0] <= max(np.sort(upper[:, 0])[:4].max(), np.sort(lower[:, 0])[:4].max(), .03)]
    rough = (.5*(np.interp(.05, upper[::-1, 0], upper[::-1, 1])-np.interp(.05, lower[::-1, 0], lower[::-1, 1])))**2/.1

    def fit(turn):
        c, s = math.cos(turn), math.sin(turn)
        a, b, middle = c*points[:, 0]+s*points[:, 1], c*points[:, 1]-s*points[:, 0], 0.
        for _ in range(12):
            w = b-middle
            wide = float(np.abs(w).max())
            v = w/wide
            terms = np.column_stack([np.ones(len(v)), v, v*v, np.abs(v)**3])
            k = np.linalg.lstsq(terms, a, rcond=None)[0]
            if not k[2] > 0:
                return math.inf, None, None
            step = float(np.clip(-k[1]/(2*k[2]), -.5, .5))*wide
            middle += step
            if abs(step) < 1e-12:
                break
        radius = wide*wide/(2*k[2])
        x = k[0]+radius/2
        return float(((terms@k-a)**2).sum()), np.array([c*x-s*middle, s*x+c*middle]), radius
    turn = 0.
    if len(points) >= 9:
        tried = np.linspace(-.4, .4, 33)
        best = int(np.argmin([fit(t)[0] for t in tried]))
        low, high = tried[max(best-1, 0)], tried[min(best+1, len(tried)-1)]
        for _ in range(30):
            a, b = low+.382*(high-low), high-.382*(high-low)
            low, high = (low, b) if fit(a)[0] < fit(b)[0] else (a, high)
        turn = .5*(low+high)
    _, focus, radius = fit(turn)
    if focus is None or not .5*rough < radius < 2*rough:
        turn, focus = 0., np.array([rough/2, 0.])
    axis = math.cos(turn)*e+math.sin(turn)*up
    return (focus[0]-1)*e+focus[1]*up, math.atan2(axis[1], axis[0])


def prepare(mesh, straight=1e-4, faults=None):
    """The wing of a mesh, for the cut-cell program. Raises MeshError with the reason when there is a fault, or when the trailing edge is off a
    straight line by more than `straight` root chords, which the program cannot follow. `faults` saves a second `check`."""
    faults = check(mesh) if faults is None else faults
    if faults:
        raise MeshError("; ".join(map(str, faults)))
    half = right_half(mesh)
    links = np.concatenate([mesh.faces[:, :2], mesh.faces[:, 1:]])
    count = len(np.unique(lowest(links, len(mesh.points))[mesh.faces]))
    if count > 1:
        raise MeshError(f"{count} separate bodies; the wing must be one closed surface")
    must_mirror(mesh, half)
    edge = trailing_edge(half)
    tip = float(half.points[:, 1].max())
    root = section(half, 1e-9*tip, edge[0, [0, 2]])
    scale = 1/float(np.linalg.norm(two_sides(root)[0]))
    points = (half.points-edge[0])*scale+[1., 0., 0.]
    edge = (edge-edge[0])*scale+[1., 0., 0.]
    tip = float(points[:, 1].max())
    lean, rise = (edge[-1, 0]-1)/tip, edge[-1, 2]/tip
    line = np.column_stack([1+lean*edge[:, 1], rise*edge[:, 1]])
    off = np.hypot(edge[:, 0]-line[:, 0], edge[:, 2]-line[:, 1])
    if off.max() > straight:
        raise MeshError(f"the trailing edge is not straight: {off.max():.2g} root chords off the line from root to tip at y = {edge[off.argmax(), 1]/scale:.4g}")
    # What the edge is off the line, the whole section is moved by. Moving the edge alone would leave it outside its own section.
    points[:, 0] -= np.interp(points[:, 1], edge[:, 1], edge[:, 0]-line[:, 0])
    points[:, 2] -= np.interp(points[:, 1], edge[:, 1], edge[:, 2]-line[:, 1])
    on_line = np.column_stack([line[:, 0], edge[:, 1], line[:, 1]])
    on = [int(np.linalg.norm(points-p, axis=1).argmin()) for p in on_line]
    points[:, 2] -= rise*points[:, 1]
    points[on, 0], points[on, 2] = 1+lean*points[on, 1], 0.       # exactly on the line
    shape = SurfaceMesh(points, half.faces, half.part, half.names)
    ys = np.linspace(1e-9, 1-1e-6, STATIONS)*tip
    rows, reach, table = [], np.inf, edges(shape)
    for y in ys:
        curve = section(shape, y, (1+lean*y, 0.), table)
        e, upper, lower = two_sides(curve)
        focus, axis = nose_focus(curve)
        rows.append([y, *e, tail_slope(upper, 1), tail_slope(lower, -1), *focus, axis])
        reach = min(reach, sheet_length(e, upper, lower))
    if 1-reach > DEEPEST:
        raise MeshError(f"no room for the vortex sheet: from the trailing edge it fits only {reach:.2g} root chords into the wing, and {1-DEEPEST:g} are needed. "
                        "The sections are cambered or turned too far from the x axis, or the tip chord is too short")
    rows = np.array(rows)
    chord = np.hypot(rows[:, 1], rows[:, 2])
    rows[0, 0], rows[-1, 0] = 0., tip
    area = float(np.sum(.5*(chord[1:]+chord[:-1])*np.diff(rows[:, 0])))
    return Wing(shape, tip, float(lean), float(rise), area, 1-reach, rows)


def describe(source, out=None):
    """What `aero mesh` prints about an STL file, and whether the cut-cell program can use the wing. With `out` it is written for it."""
    mesh = read_stl(source)
    low, high = mesh.points.min(axis=0), mesh.points.max(axis=0)
    lines = [f"{len(mesh.faces)} triangles, {len(mesh.points)} points, parts: {', '.join(mesh.names)}",
             "from ("+", ".join(f"{v:.5g}" for v in low)+") to ("+", ".join(f"{v:.5g}" for v in high)+")"]
    faults = check(mesh)
    if faults:
        return [*lines, *map(str, faults)], False
    lines.append("no faults")
    try:
        wing = prepare(mesh, faults=faults)
    except MeshError as error:
        return [*lines, f"not for the cut-cell program: {error}"], False
    root, tip = (float(np.hypot(*wing.stations[k, 1:3])) for k in (0, -1))
    lines += [f"semispan {wing.tip:.5g}, tip chord {tip:.5g}, aspect ratio {2*wing.tip**2/wing.area:.4g}, with a root chord of {root:.3g}",
              f"trailing edge: {math.degrees(math.atan(wing.lean)):.3g} degrees back, {math.degrees(math.atan(wing.rise)):.3g} degrees up, "
              f"corner {math.degrees(np.arctan(wing.stations[0, 3:5]).sum()):.4g} degrees at the root and {math.degrees(np.arctan(wing.stations[-1, 3:5]).sum()):.4g} at the tip"]
    if out:
        write_wing(out, wing)
        lines.append(f"Wing in {out}")
    return lines, True


def sheet_length(e, upper, lower):
    """How far ahead of the tail, along x, a flat sheet stays well inside a section: within 0.7 of its half thickness from its middle, and
    no nearer to the nose than its focus, where the half thickness is twice the distance from the nose. On a nose of few flat pieces that place can
    be missing, so the focus of the parabola through the thickness at 5% of the chord, t^2 / 4x, is a second bound. A ten-thousandth of a chord is let
    pass, because next to the edge the section is no thicker than the rounding of some files."""
    q = e@e
    d = np.arange(1, 5000)/5000*e[0]
    along, across = 1-d*e[0]/q, d*e[1]/q
    top, bottom = (np.interp(along, side[::-1, 0], side[::-1, 1]) for side in (upper, lower))
    half = .5*(top-bottom)
    focus = .25*np.interp(.05, along[::-1], half[::-1])**2/.05
    out = (np.abs(across-.5*(top+bottom)) > .7*half+1e-4) | (half > 2*along) | (along < focus)
    return float(d[max(out.argmax()-1, 0)] if out.any() else d[-1])


def write_wing(path, wing):
    """The input of prototypes/amrex-wing with `mesh=`."""
    faces = np.unique(wing.mesh.faces, return_inverse=True)
    points, faces = wing.mesh.points[faces[0]], faces[1].reshape(-1, 3)
    lines = ["telltale-wing 2", " ".join(f"{v:.17g}" for v in (wing.tip, wing.lean, wing.rise, wing.area, wing.sheet)), str(len(wing.stations))]
    lines += [" ".join(f"{v:.17g}" for v in row) for row in wing.stations]
    lines.append(str(len(points)))
    lines += [f"{x:.17g} {y:.17g} {z:.17g}" for x, y, z in points]
    lines.append(str(len(faces)))
    lines += [f"{a} {b} {c}" for a, b, c in faces]
    Path(path).write_text("\n".join(lines)+"\n", encoding="utf-8", newline="\n")
