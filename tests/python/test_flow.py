"""`aero flow` without its solver: the points it asks for, and the page it makes of an output that is known."""
import base64
import json
import re
import subprocess
import sys

import numpy as np
import pytest

from aeroflow import cli, flow
from aeroflow.surface_mesh import apart, prepare, section, wing_mesh, write_stl, write_wing

SHAPE = dict(sweep=20., twist=-4., dihedral=5.)
STREAM = np.array([.998, .02, .06])


@pytest.fixture(scope="module")
def wing():
    return prepare(wing_mesh(6, .12, 24, 10, **SHAPE))


def numbers(text, kind):
    return np.frombuffer(base64.b64decode(text), kind)


def solver(cells):
    """Stands in for the solver: the same speed everywhere, and pieces of wall in the middle of the triangles."""
    def run(command, cwd, **_):
        words = dict(w.split("=") for w in command if "=" in w)
        wing = flow.read_wing(cwd/words["mesh"])
        corners = flow.in_space(wing).corners
        area = -.5*np.cross(corners[:, 1]-corners[:, 0], corners[:, 2]-corners[:, 0])      # into the wing
        rows = np.column_stack([corners.mean(axis=1), area, np.tile(STREAM, (len(area), 1))])
        for part in range(2):
            np.savetxt(cwd/f"flow-wall-{part}.csv", rows[part::2], delimiter=",", header="x,y,z,area_x,area_y,area_z,u,v,w", comments="")
        points = np.loadtxt(cwd/words["points"])
        used = np.full(len(points), 1/cells)
        used[5] = -1
        np.savetxt(cwd/"flow-points.csv", np.column_stack([points, np.where(used[:, None] > 0, STREAM, 0), used]), delimiter=",", header="x,y,z,u,v,w,cell", comments="")
        lines = [[k, 0, 0, *(p+t*STREAM), *STREAM] for k, p in enumerate(np.loadtxt(cwd/words["lines"])) for t in np.linspace(0, 4, 9)]
        np.savetxt(cwd/"flow-lines-0.csv", lines, delimiter=",", header="line,end,led,x,y,z,u,v,w", comments="")
        report = dict(cells_per_chord=cells, cells=1000, aspect=6., runs=[dict(alpha=float(words["alpha"]), cl_circulation=.25, y=[.5, 1.5, 2.5], circulation=[.12, .1, .06])])
        return subprocess.CompletedProcess(command, 0, json.dumps(report)+"\n", "")
    return run


@pytest.fixture
def made(tmp_path, monkeypatch):
    write_stl(tmp_path/"my<wing.stl" if sys.platform != "win32" else tmp_path/"my-wing.stl", wing_mesh(6, .12, 24, 10, **SHAPE))
    source = next(tmp_path.glob("*.stl"))
    monkeypatch.setattr(flow.subprocess, "run", solver(16))
    return source, tmp_path/"out", flow.run(source, tmp_path/"out", cells=16, processes=1, solver=sys.executable)


def test_the_prepared_wing_comes_back_from_its_file(wing, tmp_path):
    write_wing(tmp_path/"wing.txt", wing)
    back = flow.read_wing(tmp_path/"wing.txt")
    assert (back.tip, back.lean, back.rise, back.area, back.sheet) == (wing.tip, wing.lean, wing.rise, wing.area, wing.sheet)
    assert np.array_equal(back.stations, wing.stations)
    assert np.array_equal(back.mesh.corners, wing.mesh.corners)


@pytest.mark.parametrize("part", [.03, .5, .98])
def test_a_slice_lies_around_the_section(wing, part):
    y = part*wing.tip
    shape = flow.in_space(wing)
    points = flow.slice_points(wing, shape, y)
    assert points.shape == (len(flow.RINGS), flow.AROUND, 3)
    assert np.all(points[..., 1] == y)
    curve = section(shape, y)
    chord = np.linalg.norm(curve-curve[0], axis=1).max()
    for ring, distance in zip(points, flow.RINGS):
        away = apart(ring[:, [0, 2]], curve)/chord
        assert np.abs(away-distance).max() < 6e-4                # the section has flat pieces, the slice's inner line has others
    assert np.allclose(points[:, 0], points[:, -1])              # closed around the tail
    inner = points[0][:, [0, 2]]
    x, z = inner.T
    turns = (x*np.roll(z, -1)-np.roll(x, -1)*z).sum()/2
    x, z = curve.T
    assert turns > (x*np.roll(z, -1)-np.roll(x, -1)*z).sum()/2   # outside the section, not inside


def test_the_streamlines_start_in_front_of_the_wing(wing):
    starts = flow.line_starts(wing)
    assert starts.shape == (len(flow.STATIONS)+len(flow.BESIDE), len(flow.HEIGHTS), 3)
    points = flow.in_space(wing).points
    for row in starts:
        near = points[np.abs(points[:, 1]-min(row[0, 1], wing.tip)) < .4]
        assert row[0, 0] < near[:, 0].min()
        assert near[:, 2].min() > row[:, 2].min() and near[:, 2].max() < row[:, 2].max()


def test_a_value_on_the_mesh_is_the_one_of_the_wall_around_it(wing):
    shape = flow.in_space(wing)
    fine = wing_mesh(6, .12, 96, 60, **SHAPE)
    corners = fine.corners
    across = np.cross(corners[:, 1]-corners[:, 0], corners[:, 2]-corners[:, 0])
    size = np.linalg.norm(across, axis=1)
    at, out = corners.mean(axis=1), across/size[:, None]
    slope = np.array([.3, -.1, 0.])
    found = flow.on_mesh(shape, at, out, size, at@slope+np.where(out[:, 2] > 0, 1, -1), .05)
    inner = (shape.points[:, 1] > .1) & (shape.points[:, 1] < 2.9) & (shape.points[:, 0]-wing.lean*shape.points[:, 1] < .95) & (shape.points[:, 0]-wing.lean*shape.points[:, 1] > .1)
    facing = np.zeros(len(shape.points))
    for k in range(3):
        np.add.at(facing, shape.faces[:, k], np.cross(shape.corners[:, 1]-shape.corners[:, 0], shape.corners[:, 2]-shape.corners[:, 0])[:, 2])
    wanted = shape.points@slope+np.sign(facing)
    assert np.abs(found-wanted)[inner].max() < .01               # each side keeps its own value
    assert min((facing[inner] > 0).sum(), (facing[inner] < 0).sum()) > 100
    assert inner.sum() > 200


def test_the_page_holds_the_results_and_needs_no_network(made):
    source, folder, lines = made
    assert "lift coefficient 0.2500 at 4 degrees" in lines[0] and "view.html" in lines[-1]
    page = (folder/"view.html").read_text(encoding="utf-8")
    assert not re.search(r"(?:src|href)=|https?://|@import|url\(", page)
    data = json.loads(re.search(r"const D=(\{.*\}),\$=", page).group(1))
    assert data["name"] == source.stem
    wanted = 1-STREAM@STREAM
    value = numbers(data["mesh"]["value"], "<i2")/8000
    assert len(value) == len(numbers(data["mesh"]["position"], "<f4"))/3
    assert np.allclose(value, wanted, atol=2e-4)
    assert len(data["cuts"]) == len(flow.STATIONS)
    first = numbers(data["cuts"][0]["value"], "<i2")
    assert len(first) == data["cuts"][0]["rings"]*data["cuts"][0]["around"]
    assert first[5] == -32768 and np.allclose(np.delete(first, 5)/8000, wanted, atol=2e-4)       # the point that was inside
    for cut in data["cuts"]:
        assert cut["upper"] and cut["lower"]
        assert all(-.05 < x < 1.05 for x, _ in cut["upper"]+cut["lower"])
    assert len(data["lines"]) == (len(flow.STATIONS)+len(flow.BESIDE))*len(flow.HEIGHTS)
    alpha = np.radians(4)
    assert np.allclose(numbers(data["wake"]["up"], "<f4"), STREAM[2]*np.cos(alpha)-STREAM[0]*np.sin(alpha), atol=1e-6)
    assert np.allclose(data["load"], np.column_stack([np.array([.5, 1.5, 2.5])/3, [.24, .2, .12]]), atol=1e-4)


def test_the_page_keeps_the_upper_and_the_lower_side_apart(made):
    _, folder, _ = made
    for path in folder.glob("flow-wall-*.csv"):
        rows = np.loadtxt(path, delimiter=",", skiprows=1)
        rows[:, 6:] = 0
        rows[:, 6] = np.where(rows[:, 5] < 0, 1.4, .6)           # the area points into the wing, so this is fast above
        np.savetxt(path, rows, delimiter=",", header="x,y,z,area_x,area_y,area_z,u,v,w", comments="")
    data = flow.results(folder)
    shape = flow.in_space(flow.read_wing(folder/"wing.txt"))
    corners, up = shape.corners, np.zeros(len(shape.points))
    for k in range(3):
        np.add.at(up, shape.faces[:, k], np.cross(corners[:, 1]-corners[:, 0], corners[:, 2]-corners[:, 0])[:, 2])
    x, y = shape.points[:, 0]-np.tan(np.radians(20))*shape.points[:, 1], shape.points[:, 1]
    inner = (x > .2) & (x < .8) & (y > .2) & (y < 2.8)
    value = numbers(data["mesh"]["value"], "<i2")/8000
    assert inner.sum() > 50 and np.allclose(value[inner], np.where(up[inner] > 0, 1-1.4**2, 1-.6**2), atol=.01)
    for cut in data["cuts"]:
        assert all(v < 0 for x, v in cut["upper"] if .2 < x < .9) and all(v > 0 for x, v in cut["lower"] if .2 < x < .9)


def test_the_page_knows_which_fit_made_the_pressure(made):
    _, folder, _ = made
    report, wing = json.loads((folder/"flow.json").read_text(encoding="utf-8")), flow.read_wing(folder/"wing.txt")
    assert flow.results(folder)["run"]["fit"] == 0               # a report that does not name it is from before the new fit
    (folder/"flow.json").write_text(json.dumps(report|dict(fit=1)), encoding="utf-8")
    assert flow.results(folder)["run"]["fit"] == 1
    # The first version of the prepared wing had no focus of the nose.
    lines = (folder/"wing.txt").read_text(encoding="utf-8").replace("telltale-wing 2", "telltale-wing 1").splitlines()
    count = len(wing.stations)
    start = next(k for k, line in enumerate(lines) if line.split() == [str(count)])+1
    lines[start:start+count] = [" ".join(line.split()[:5]) for line in lines[start:start+count]]
    (folder/"wing.txt").write_text("\n".join(lines), encoding="utf-8")
    assert np.array_equal(flow.read_wing(folder/"wing.txt").stations, wing.stations[:, :5])


def test_the_page_can_be_written_again_and_old_files_go(made, monkeypatch, capsys):
    source, folder, _ = made
    (folder/"view.html").unlink()
    monkeypatch.setattr(sys, "argv", ["aero", "flow", "--out", str(folder)])
    cli.main()
    assert (folder/"view.html").exists() and "Open" in capsys.readouterr().out
    (folder/"flow-wall-7.csv").write_text("of a run with more processes\n", encoding="utf-8")
    (folder/"notes.txt").write_text("mine\n", encoding="utf-8")
    flow.run(source, folder, cells=16, processes=1, solver=sys.executable)
    assert not (folder/"flow-wall-7.csv").exists() and (folder/"notes.txt").exists()


def test_what_goes_wrong_is_said(tmp_path, monkeypatch, capsys):
    write_stl(tmp_path/"wing.stl", wing_mesh(6, .12, 24, 10))
    monkeypatch.setattr(sys, "argv", ["aero", "flow", str(tmp_path/"wing.stl"), "--out", str(tmp_path/"out"), "--solver", str(tmp_path/"none.exe")])
    with pytest.raises(SystemExit, match="no solver at"):
        cli.main()
    monkeypatch.setattr(sys, "argv", ["aero", "flow", "--out", str(tmp_path/"empty")])
    with pytest.raises(SystemExit, match="no results in"):
        cli.main()
    monkeypatch.setattr(flow.subprocess, "run", lambda command, **_: subprocess.CompletedProcess(command, 1, '{"error": "the box is too small"}\n', ""))
    (tmp_path/"out").mkdir()
    (tmp_path/"out/view.html").write_text("of another wing\n", encoding="utf-8")
    with pytest.raises(flow.FlowError, match="the box is too small"):
        flow.solve(tmp_path/"wing.stl", tmp_path/"out", processes=1, solver=sys.executable)
    assert not (tmp_path/"out/view.html").exists()


@pytest.mark.parametrize("code, said, message", [
    (0, '{"cells": 5, "runs": [{"cl_circulation": -nan(ind)}]}', "not a number"),
    (3, '{"cells": 5, "runs": [{"cl_circulation": -nan(ind)}]}', "not a number"),
    (1, '{"error": "cannot open "C:\\a\\b""}', r'cannot open "C:\\a\\b"$'),
    (1, '{"cells": 5, "runs": [{"error": "no room"}', "no room$"),
    (3, '{"cells": 5}', "code 3"),
    (0, "", "code 0"),
    (0, '{"cells": 5, "ru', "cannot be read")])
def test_a_report_that_is_not_json(code, said, message):
    with pytest.raises(flow.FlowError, match=message):
        flow.answer(subprocess.CompletedProcess([], code, said+"\n", ""))


def test_what_is_refused_before_the_solver_runs(tmp_path, monkeypatch):
    def never(*_, **__):
        raise AssertionError("the solver was started")
    monkeypatch.setattr(flow.subprocess, "run", never)
    write_stl(tmp_path/"long.stl", wing_mesh(26, .12, 24, 10))
    with pytest.raises(flow.FlowError, match="semispan is 13 root chords"):
        flow.run(tmp_path/"long.stl", tmp_path/"out", processes=1, solver=sys.executable)
    monkeypatch.setattr(flow, "find_spec", lambda name: None)
    with pytest.raises(flow.FlowError, match="needs scipy"):
        flow.run(tmp_path/"long.stl", tmp_path/"out", processes=1, solver=sys.executable)


def test_the_streamlines_reach_past_a_swept_tip(tmp_path, monkeypatch):
    seen = {}
    def run(command, **_):
        seen.update(w.split("=") for w in command if "=" in w)
        return subprocess.CompletedProcess(command, 0, '{"cells": 5}\n', "")
    monkeypatch.setattr(flow.subprocess, "run", run)
    for sweep, least in ((0., 5.), (35., 6*np.tan(np.radians(35))+2.9)):
        write_stl(tmp_path/"wing.stl", wing_mesh(12, .12, 24, 10, sweep=sweep))
        flow.solve(tmp_path/"wing.stl", tmp_path/"out", processes=1, solver=sys.executable)
        assert float(seen["until"]) >= least
        assert np.loadtxt(tmp_path/"out/points.txt")[:, 0].max() < float(seen["until"])
