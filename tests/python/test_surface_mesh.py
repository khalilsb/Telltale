"""Surface meshes: files, faults made on purpose, the trailing edge, sections, and what the cut-cell program is given."""
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from aeroflow import surface_mesh as sm
from aeroflow.thick_panel import lofted_section, naca

ROOT = Path(__file__).resolve().parents[2]
ALL_THREE = {"sweep": 20., "twist": -4., "dihedral": 5.}
TURBOPROP = {"sweep": 3., "twist": -3., "dihedral": 3., "taper": .5, "thinning": .13/.18}
AREA = 1.2*(.2969*2/3-.126/2-.3516/3+.2843/4-.1036/5)             # of the NACA 0012 section


def wing(**angles):
    return sm.wing_mesh(4, .12, 24, 10, **angles)


def kinds(mesh, **options):
    return [f.kind.split(" (")[0] for f in sm.check(mesh, **options)]


def with_faces(mesh, faces, points=None):
    return sm.SurfaceMesh(mesh.points if points is None else points, faces, np.zeros(len(faces), int), mesh.names)


def on_the_side(mesh):
    """A triangle well inside the upper side."""
    centre = mesh.corners.mean(axis=1)
    return int(np.linalg.norm(centre-[.5, 1., .06], axis=1).argmin())


def whole(mesh):
    n = len(mesh.points)
    return sm.merged(np.concatenate([mesh.corners, (mesh.points*[1, -1, 1])[mesh.faces[:, ::-1]]]), np.zeros(2*len(mesh.faces), int), ("wing",)), n


@pytest.mark.parametrize("text", [False, True])
def test_a_wing_survives_its_file(tmp_path, text):
    mesh = wing(**ALL_THREE)
    sm.write_stl(tmp_path/"wing.stl", mesh, text=text)
    back = sm.read_stl(tmp_path/"wing.stl")
    assert len(back.points) == len(mesh.points) and len(back.faces) == len(mesh.faces)
    assert np.abs(back.corners-mesh.corners).max() < (1e-15 if text else 2e-7)
    assert sm.check(back) == []


def test_text_files_keep_their_parts(tmp_path):
    mesh = wing()
    mesh.names, mesh.part = ("wing", "tip"), (mesh.corners[:, :, 1].min(axis=1) > 1.999).astype(int)
    sm.write_stl(tmp_path/"parts.stl", mesh, text=True)
    back = sm.read_stl(tmp_path/"parts.stl")
    assert back.names == ("wing", "tip") and np.array_equal(np.bincount(back.part), np.bincount(mesh.part))
    flat = back.faces[back.part == 1]
    holed = sm.SurfaceMesh(back.points, np.delete(back.faces, np.flatnonzero(back.part == 1)[3], axis=0), np.delete(back.part, np.flatnonzero(back.part == 1)[3]), back.names)
    assert len(flat) and {(f.kind, f.part) for f in sm.check(holed)} == {("hole", "wing"), ("hole", "tip")}


@pytest.mark.parametrize("data", [b"", b"not a mesh", b"solid a\nvertex 0 0 x\n", b"solid a\nvertex 0 0 0\nvertex 1 0 0\n"])
def test_bad_files_are_refused(tmp_path, data):
    (tmp_path/"bad.stl").write_bytes(data)
    with pytest.raises(sm.MeshError):
        sm.read_stl(tmp_path/"bad.stl")


def test_near_points_become_one():
    a = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0]])
    shifts = np.random.default_rng(0).uniform(-5e-8, 5e-8, (50, 3, 3))
    assert len(sm.merged(a+shifts, np.zeros(50, int), ("a",)).points) == 3
    # Points a little further apart than the tolerance stay apart, wherever the cells of the search lie.
    row = np.arange(200)[:, None]*[1e-6, 0, 0]+[.3, .3, 0]
    corners = np.stack([row, np.tile([0., 0, 0], (200, 1)), np.tile([1., 1, 0], (200, 1))], axis=1)
    assert len(sm.merged(corners, np.zeros(200, int), ("a",)).points) == 202


def test_fine_meshes_keep_their_points(tmp_path):
    # Next to the tail the two sides are 7e-6 of the span apart, or half of that in the whole wing.
    mesh = sm.wing_mesh(11, .18, 160, 60, **TURBOPROP)
    for other in (mesh, whole(mesh)[0]):
        sm.write_stl(tmp_path/"fine.stl", other)
        back = sm.read_stl(tmp_path/"fine.stl")
        assert len(back.points) == len(other.points)
        assert not set(kinds(back)) & {"hole", "overlap", "flipped normal", "missing trailing edge"}


def test_volume_and_orientation():
    assert wing().volume() == pytest.approx(2*AREA, rel=.01)
    assert kinds(wing()) == kinds(wing(**ALL_THREE)) == []


# The faults of issue #82, each made in a good mesh.

def test_hole():
    mesh = wing()
    faults = sm.check(with_faces(mesh, np.delete(mesh.faces, on_the_side(mesh), axis=0)))
    assert [f.kind for f in faults] == ["hole"] and faults[0].count == 3
    assert np.linalg.norm(np.array(faults[0].where)-[.5, 1., .06]) < .3


def test_flipped_normal():
    mesh = wing()
    k = on_the_side(mesh)
    faces = mesh.faces.copy()
    faces[k] = faces[k, ::-1]
    faults = sm.check(with_faces(mesh, faces))
    assert [(f.kind, f.count) for f in faults] == [("flipped normal", 1)]
    turned = with_faces(mesh, mesh.faces[:, ::-1])
    assert [(f.kind, f.count) for f in sm.check(turned)][0] == ("flipped normal", len(mesh.faces))


def test_overlap():
    mesh = wing()
    k = on_the_side(mesh)
    assert "overlap" in kinds(with_faces(mesh, np.r_[mesh.faces, mesh.faces[[k]]]))          # the same triangle twice
    corners = mesh.corners
    across = np.array([[[.5, .9, -.2], [.5, 1.1, -.2], [.5, 1., .3]]])                       # one that cuts through the wing
    assert "overlap" in kinds(sm.merged(np.concatenate([corners, across]), np.zeros(len(corners)+1, int), ("wing",)))
    a, b, c = corners[k]
    inside = np.array([[a+.1*(b-a)+.1*(c-a), a+.6*(b-a)+.1*(c-a), a+.1*(b-a)+.6*(c-a)]])      # one that lies on another
    assert "overlap" in kinds(sm.merged(np.concatenate([corners, inside]), np.zeros(len(corners)+1, int), ("wing",)))


def test_tiny_and_stretched_panels():
    mesh = wing()
    k = on_the_side(mesh)
    a, b, c = mesh.points[mesh.faces[k]]

    def split(at):                                                # the triangle in three, about a point of it
        n, (i, j, m) = len(mesh.points), mesh.faces[k]
        return with_faces(mesh, np.r_[np.delete(mesh.faces, k, axis=0), [[i, j, n], [j, m, n], [m, i, n]]], np.r_[mesh.points, [at]])
    assert kinds(split((a+b+c)/3)) == []
    assert kinds(split(a+.5*(b-a)+1e-5*(c-a))) == ["stretched panel"]
    n = len(mesh.points)
    middle, size = (a+b+c)/3, 1e-6
    ring = [middle+size*(v-middle) for v in (a, b, c)]
    i, j, m = mesh.faces[k]
    faces = [[i, j, n], [j, n+1, n], [j, m, n+1], [m, n+2, n+1], [m, i, n+2], [i, n, n+2], [n, n+1, n+2]]
    assert "tiny panel" in kinds(with_faces(mesh, np.r_[np.delete(mesh.faces, k, axis=0), faces], np.r_[mesh.points, ring]))


def test_missing_trailing_edge():
    # A blunt edge: the tail points of the two sides are apart and a strip closes the gap.
    mesh = wing()
    around, strips = 48, 11
    points = mesh.points.copy()
    points[:, 2] += .01*points[:, 0]*np.where(np.arange(len(points)) < 24*strips, 1, -1)
    points = np.r_[points, points[:strips]*[1, 1, -1]]
    tail, low = np.arange(strips), len(mesh.points)+np.arange(strips)
    lower = mesh.corners[:, :, 2].mean(axis=1) < 0
    faces = mesh.faces.copy()
    faces[lower] = np.where(faces[lower] < strips, faces[lower]+len(mesh.points), faces[lower])
    strip = [[a, c, d] for a, c, d in zip(tail[:-1], low[:-1], low[1:])]+[[a, d, b] for a, d, b in zip(tail[:-1], low[1:], tail[1:])]
    blunt = with_faces(mesh, np.r_[faces, strip], points)
    faults = sm.check(blunt)
    assert any(f.kind.startswith("missing trailing edge") for f in faults) and len(mesh.points) == around*strips
    assert not any(f.kind.startswith("missing") for f in sm.check(blunt, wing=False))


# Sections and the prepared wing

@pytest.mark.parametrize("angles", [{}, ALL_THREE, {"taper": .5, "thinning": .7, "twist": -3.}])
def test_sections_are_the_formula(angles):
    mesh = sm.wing_mesh(4, .12, 96, 20, **angles)
    semispan = 1+angles.get("taper", 1.)
    for part in (.1, .5, .93):
        curve = sm.section(sm.right_half(mesh), part*semispan)
        lead, chord, up = lofted_section(part*semispan, semispan, **angles)
        x = .5*(1-np.cos(np.linspace(0, math.pi, 3001)))
        exact = np.concatenate([lead+x[:, None]*chord+side*naca(x, .12)[:, None]*up for side in (1, -1)])
        assert np.linalg.norm(curve[:, None]-exact, axis=2).min(axis=1).max() < 3e-4*np.linalg.norm(chord)
        assert np.allclose(curve[0], lead+chord, atol=1e-9)
        assert (curve[3]-curve[-3])@up > 0                        # the upper side first


def test_prepared_wing():
    made = sm.prepare(sm.wing_mesh(4, .12, 96, 20, **ALL_THREE))
    lead, chord, _ = lofted_section(np.array([0., 2.]), 2., **ALL_THREE)
    tail = lead+chord
    assert made.tip == pytest.approx(2) and made.lean == pytest.approx((tail[1, 0]-tail[0, 0])/2) and made.rise == pytest.approx(tail[1, 1]/2)
    slope = -.6*(.14845-.126-.7032+.8529-.4144)
    assert np.allclose(made.stations[:, 3:5], slope, rtol=5e-3)
    radius = 1.1019*.12**2                                        # of the nose
    size = np.hypot(*made.stations[:, 1:3].T)
    assert np.abs(made.stations[:, 5:7]+(1-radius/2)*made.stations[:, 1:3]).max() < .05*radius
    assert np.abs(made.stations[:, 7]-np.arctan2(made.stations[:, 2], made.stations[:, 1])).max() < 5e-3 and np.all(size > .9)
    assert np.allclose(made.stations[-1, 1:3], chord[1], atol=1e-6)
    assert made.area == pytest.approx(2, rel=1e-3) and .4 < made.sheet < .46
    # The edge lies on the grid's plane exactly.
    assert (made.mesh.points[:, 2] == 0).sum() >= 21


def test_place_size_and_the_other_half_do_not_matter(tmp_path):
    mesh = wing(**ALL_THREE)
    plain = sm.prepare(mesh)
    moved = sm.SurfaceMesh(2.5*mesh.points+[3., 0., -1.], mesh.faces, mesh.part, mesh.names)
    both, n = whole(mesh)
    lid = sm.tip_faces(11*np.arange(48))[:, ::-1]                  # closes the root
    closed = with_faces(mesh, np.r_[mesh.faces, lid])
    for other in (moved, both, closed):
        found = sm.prepare(other)
        assert np.allclose(found.stations, plain.stations, atol=1e-6) and found.area == pytest.approx(plain.area) and found.sheet == pytest.approx(plain.sheet, abs=5e-4)
        assert found.mesh.volume() == pytest.approx(plain.mesh.volume(), rel=1e-6)
    sm.write_wing(tmp_path/"wing.txt", plain)
    words = (tmp_path/"wing.txt").read_text(encoding="utf-8").split()
    assert words[:2] == ["telltale-wing", "2"] and float(words[2]) == plain.tip and len(words) == 2+5+1+65*8+1+3*n+1+3*len(plain.mesh.faces)


@pytest.mark.parametrize("panels, camber, thickness, tolerance", [
    (96, 0, .12, .03), (96, .02, .12, .03), (96, .04, .12, .03), (96, .03, .18, .03), (48, .04, .12, .03), (24, 0, .12, .1), (24, .04, .12, .6), (12, 0, .18, .3)])
def test_the_focus_of_a_nose(panels, camber, thickness, tolerance):
    x = .5*(1-np.cos(np.linspace(0, np.pi, panels+1)))
    t = 5*thickness*(.2969*np.sqrt(x)+x*(-.126+x*(-.3516+x*(.2843-.1036*x))))
    line = np.where(x < .4, camber/.16*(.8*x-x*x), camber/.36*(.2+.8*x-x*x))
    turn = np.arctan(np.where(x < .4, 2*camber/.16*(.4-x), 2*camber/.36*(.4-x)))
    upper, lower = (np.column_stack([x-s*t*np.sin(turn), line+s*t*np.cos(turn)]) for s in (1, -1))
    curve = np.concatenate([upper[::-1], lower[1:]])
    radius = 1.1019*thickness**2
    for size, angle in ((1, 0), (.5, .1)):                        # any size and incidence
        c, s = size*np.cos(angle), size*np.sin(angle)
        focus, axis = sm.nose_focus(curve@[[c, s], [-s, c]])
        true = radius/2*np.array([np.cos(turn[0]), np.sin(turn[0])])-curve[0]
        assert np.linalg.norm(focus-true@[[c, s], [-s, c]]) < tolerance*radius*size
        assert abs(axis-angle-turn[0]) < (.03 if panels >= 48 else .25)


def test_wings_the_program_cannot_follow():
    mesh = wing()
    bent = sm.SurfaceMesh(mesh.points.copy(), mesh.faces, mesh.part, mesh.names)
    bent.points[:, 0] += np.maximum(0, mesh.points[:, 1]-1)*.2     # a kink at half the span
    assert sm.check(bent) == []
    with pytest.raises(sm.MeshError, match="not straight"):
        sm.prepare(bent)
    shifted = sm.SurfaceMesh(whole(mesh)[0].points+[0, .03, 0], *[getattr(whole(mesh)[0], k) for k in ("faces", "part", "names")])
    with pytest.raises(sm.MeshError, match="cross the plane of symmetry"):
        sm.prepare(shifted)
    both = whole(mesh)[0]
    x, y, z = both.points.T
    for changed in ((x, y, np.where(y < 0, 1.1*z, z)), (x+.36*y, y, z), (x, y, z+.1*y), (x, y, z-.03*y*(x-.25)), (x, np.where(y < 0, 1.1*y, y), z)):
        with pytest.raises(sm.MeshError, match="mirror"):       # thicker, oblique, banked, twisted in opposite ways, longer
            sm.prepare(sm.SurfaceMesh(np.column_stack(changed), both.faces, both.part, both.names))
    # A closed body inside the wing.
    small = .1*(mesh.points*[1, 1, 1])+[.4, .5, 0]
    inner = sm.SurfaceMesh(np.r_[mesh.points, small], np.r_[mesh.faces, mesh.faces+len(mesh.points), sm.tip_faces(11*np.arange(48))[:, ::-1]+len(mesh.points)],
                           np.zeros(2*len(mesh.faces)+46, int), mesh.names)
    assert sm.check(inner) == []
    with pytest.raises(sm.MeshError, match="separate bodies"):
        sm.prepare(inner)
    with pytest.raises(sm.MeshError, match="hole"):
        sm.prepare(with_faces(mesh, np.delete(mesh.faces, on_the_side(mesh), axis=0)))


def test_the_command(tmp_path):
    def run(mesh, *more):
        sm.write_stl(tmp_path/"wing.stl", mesh)
        done = subprocess.run([sys.executable, "-m", "aeroflow.cli", "mesh", str(tmp_path/"wing.stl"), *more], capture_output=True, text=True, encoding="utf-8",
                              env={**os.environ, "PYTHONPATH": str(ROOT/"python"), "PYTHONIOENCODING": "utf-8"})
        return done.returncode, done.stdout+done.stderr
    mesh = wing(**ALL_THREE)
    code, text = run(mesh, "--out", str(tmp_path/"wing.txt"))
    assert code == 0 and "no faults" in text and "aspect ratio 4" in text and (tmp_path/"wing.txt").stat().st_size > 1000
    code, text = run(with_faces(mesh, np.delete(mesh.faces, on_the_side(mesh), axis=0)))
    assert code == 1 and "hole, 3 found" in text
    (tmp_path/"wing.stl").write_bytes(b"nothing")
    done = subprocess.run([sys.executable, "-m", "aeroflow.cli", "mesh", str(tmp_path/"wing.stl")], capture_output=True, text=True,
                          env={**os.environ, "PYTHONPATH": str(ROOT/"python")})
    assert done.returncode == 1 and "not an STL file" in done.stderr


def equal_steps(count, thickness, shift, strips=12):
    """A half wing whose section has pieces of equal length, so that the nose is coarse."""
    fine = np.linspace(0, 2*math.pi, 20001)
    curve = sm.surface_points(fine, 0*fine, 2., thickness)[:, [0, 2]]
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(curve, axis=0), axis=1))]
    angle = np.interp(np.r_[0, np.arange(1, count)+shift]*s[-1]/count, s, fine)
    y, ring = np.linspace(0, 2, strips+1), len(angle)
    points = sm.surface_points(np.repeat(angle, strips+1), np.tile(y, ring), 2., thickness, sweep=20.)
    k, j = (v.ravel() for v in np.meshgrid(np.arange(ring), np.arange(strips), indexing="ij"))
    n = strips+1
    a, b, c, d = n*k+j, n*k+j+1, n*((k+1)%ring)+j+1, n*((k+1)%ring)+j
    return points, np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])


def joined(right, left):
    """A whole wing of two halves with other triangles. The seam and the tips do not fit, so it is for `must_mirror` only."""
    (p, f), (q, g) = right, left
    return sm.SurfaceMesh(np.r_[p, q*[1, -1, 1]], np.r_[f, g[:, ::-1]+len(p)], np.zeros(len(f)+len(g), int))


@pytest.mark.parametrize("count, thickness", [(100, .12), (60, .12), (60, .18), (200, .12)])
def test_halves_of_other_triangles_are_mirror_images(count, thickness):
    good = joined(equal_steps(count, thickness, 0), equal_steps(count, thickness, -.5))
    sm.must_mirror(good, sm.right_half(good))
    for change in ([[1, .36, 0], [0, 1, 0], [0, 0, 1]], [[1, 0, 0], [0, 1, 0], [0, .1, 1]]):      # oblique, banked
        bad = sm.SurfaceMesh(good.points@np.array(change).T, good.faces, good.part, good.names)
        with pytest.raises(sm.MeshError, match="mirror"):
            sm.must_mirror(bad, sm.right_half(bad))


def test_half_of_a_whole_wing_can_be_prepared():
    mesh = whole(wing())[0]
    half = sm.right_half(mesh)
    assert half.points[:, 1].min() == 0 and sm.prepare(half).area == pytest.approx(sm.prepare(mesh).area)


@pytest.mark.parametrize("count", [40, 100, 200])
def test_the_sheet_stays_off_a_coarse_nose(count):
    points, faces = equal_steps(count, .12, 0)
    curve = sm.section(sm.SurfaceMesh(points, faces, np.zeros(len(faces), int)), 1.)
    e, upper, lower = sm.two_sides(curve)
    assert .004 < 1-sm.sheet_length(e, upper, lower) < .012        # the focus of the round nose is 0.008 behind it


def test_wings_without_room_for_the_sheet():
    # The program stops when the sheet cannot reach 0.3 root chords into every section, so the file must not be written.
    assert sm.prepare(turned(wing(), 4.)).sheet < .7
    for mesh in (turned(wing(), 8.), wing(taper=.2), bowed(wing(), .04)):
        assert sm.check(mesh) == []
        with pytest.raises(sm.MeshError, match="no room"):
            sm.prepare(mesh)


def turned(mesh, angle):
    """Nose up, about the y axis."""
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    return sm.SurfaceMesh(mesh.points@np.array([[c, 0, -s], [0, 1, 0], [s, 0, c]]), mesh.faces, mesh.part, mesh.names)


def bowed(mesh, camber):
    x = mesh.points[:, 0]
    line = np.where(x < .4, camber/.16*(.8*x-x*x), camber/.36*(.2+.8*x-x*x))
    return sm.SurfaceMesh(mesh.points+line[:, None]*[0, 0, 1], mesh.faces, mesh.part, mesh.names)


@pytest.mark.parametrize("bow", [1e-5, 5e-5, 9e-5])
def test_a_trailing_edge_a_little_off_the_line(bow):
    # The sections go with the edge, so the corner and the room for the sheet stay the same.
    mesh = sm.wing_mesh(4, .12, 96, 20)
    plain = sm.prepare(mesh)
    mesh.points[:, 2] += bow*np.sin(math.pi*mesh.points[:, 1]/2)
    found = sm.prepare(mesh)
    assert np.allclose(found.stations[:, 3:5], plain.stations[:, 3:5], atol=2e-4) and found.sheet == pytest.approx(plain.sheet, abs=1e-3)


@pytest.mark.parametrize("digits", [4, 5])
def test_rounded_coordinates(tmp_path, digits):
    mesh = sm.wing_mesh(6, .12, 48, 20, **ALL_THREE)
    plain = sm.prepare(mesh)
    mesh.points = np.round(mesh.points, digits)
    sm.write_stl(tmp_path/"rounded.stl", mesh, text=True)
    found = sm.prepare(sm.read_stl(tmp_path/"rounded.stl"))
    corner = [np.degrees(np.arctan(w.stations[:, 3:5]).sum(axis=1)) for w in (found, plain)]
    assert np.abs(corner[0]-corner[1]).max() < (.35 if digits == 4 else .05) and found.sheet == pytest.approx(plain.sheet, abs=.02)


def test_a_partly_sharp_nose_is_not_the_trailing_edge():
    # Evenly spaced panels make the thin nose near the tip sharper than 60 degrees, and sweep puts it behind most of the tail.
    around, y = np.linspace(0, 1, 21), np.linspace(0, 3, 21)
    angle = np.r_[np.arccos(2*(1-around)-1), 2*math.pi-np.arccos(2*around[1:-1]-1)]
    ring = len(angle)
    points = sm.surface_points(np.repeat(angle, 21), np.tile(y, ring), 3., .15, sweep=30., taper=.5, thinning=.4)
    k, j = (v.ravel() for v in np.meshgrid(np.arange(ring), np.arange(20), indexing="ij"))
    a, b, c, d = 21*k+j, 21*k+j+1, 21*((k+1)%ring)+j+1, 21*((k+1)%ring)+j
    faces = np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1), sm.tip_faces(21*np.arange(ring)+20)])
    mesh = sm.SurfaceMesh(points, faces, np.zeros(len(faces), int))
    assert sm.check(mesh) == []
    edge = sm.trailing_edge(mesh)
    assert len(edge) == 21 and np.allclose(edge[:, 1], y)


def test_corner_angle_of_a_tail():
    side = np.array([[1., 0.], [.5, .06], [0., 0.]])
    assert sm.tail_slope(side, 1) == pytest.approx(.12)
    x = .5*(1+np.cos(np.linspace(0, math.pi, 97)))
    height = naca(x, .12)
    assert sm.tail_slope(np.column_stack([x, -height]), -1) == pytest.approx(.14535, rel=3e-3)
    # With 6% camber the lower side lies above the chord line at the tail: 0.2 up from the mean line, less than half of it down.
    line = .06/.36*(.2+.8*x-x*x)
    upper, lower = (sm.tail_slope(np.column_stack([x, line+s*height]), s) for s in (1, -1))
    assert lower == pytest.approx(.14535-.2, abs=1e-3) and upper == pytest.approx(.14535+.2, abs=1e-3)
