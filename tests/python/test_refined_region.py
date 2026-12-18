"""A refined region: bad ones are refused in every build, good ones need AMReX."""
import json
import subprocess

import jsonschema
import pytest

from test_golden import ROOT, executable

REGION = dict(lower=[-3, -1.5], upper=[3, 1.5])


def make_case(region=REGION, shift=(0, 0), cells=80):
    case = json.loads((ROOT/"verification/joukowski/case.json").read_text(encoding="utf-8"))
    case["grid"] = dict(cells=[cells, cells], translation_fraction=list(shift), refined_region=region)
    return case


def run(tmp_path, case):
    config, out = tmp_path/"case.json", tmp_path/"out"
    config.write_text(json.dumps(case), encoding="utf-8")
    proc = subprocess.run([executable(), "--case", config, "--out", out], capture_output=True, text=True)
    return proc, out


def test_schema_needs_both_corners():
    validator = jsonschema.Draft202012Validator(
        json.loads((ROOT/"schemas/case.schema.json").read_text(encoding="utf-8")))
    validator.validate(make_case())
    assert not validator.is_valid(make_case(region=dict(lower=[-3, -1.5])))


def test_cylinder_has_no_region(tmp_path):
    case = json.loads((ROOT/"verification/cylinder/case.json").read_text(encoding="utf-8"))
    case["grid"]["refined_region"] = REGION
    schema = json.loads((ROOT/"schemas/case.schema.json").read_text(encoding="utf-8"))
    assert not jsonschema.Draft202012Validator(schema).is_valid(case)
    proc, _ = run(tmp_path, case)
    assert proc.returncode == 2 and "refined_region requires an airfoil case" in proc.stderr


@pytest.mark.parametrize("change, message", [
    (dict(region=dict(lower=[-3, -1.5], upper=[6, 1.5])), "a margin of two inside the box"),
    (dict(region=dict(lower=[-3, -1.5], upper=[1.5, 1.5])), "five fine cells beyond the airfoil"),
    (dict(shift=(0, .5)), "the chord line must lie on a coarse grid line"),
    (dict(shift=(0, 8e-10)), "the chord line must lie on a coarse grid line"),
    (dict(cells=81), "the cell counts must be even"),
], ids=["outside the box", "cuts the airfoil", "chord between lines", "chord almost on a line", "odd cells"])
def test_bad_regions_are_refused(tmp_path, change, message):
    proc, out = run(tmp_path, make_case(**change))
    assert proc.returncode == 2 and message in proc.stderr, proc.stderr
    assert not out.exists()


def test_displacement_is_refused(tmp_path):
    case = make_case()
    case["wall_normal_speed"] = [0.]*case["geometry"]["panels"]
    proc, _ = run(tmp_path, case)
    assert proc.returncode == 2 and "displacement needs a uniform grid" in proc.stderr, proc.stderr


def test_region_runs_or_names_the_missing_option(tmp_path):
    proc, out = run(tmp_path, make_case())
    if proc.returncode == 2:
        assert "TELLTALE_AMREX=ON" in proc.stderr, proc.stderr
        return
    assert proc.returncode == 0, proc.stderr
    diagnostics = json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))
    assert diagnostics["interface_mass_imbalance"] < 1e-10
    assert diagnostics["circulation"] == pytest.approx(diagnostics["analytic_circulation"], rel=2e-3)


def test_the_frame_takes_a_region(tmp_path):
    """In the trailing-edge bisector frame the region turns with the section, about the same point,
    and the solve covers the smallest box of the turned grid that holds it. That is the solve of the
    section turned beforehand, in the chord frame, with that box given as its region."""
    import cmath
    import math
    from aeroflow.airfoil import polygon, solve_frame
    from test_airfoil_points import drooped, points

    pts, region = drooped(points()), dict(lower=[-2.6, -1.2], upper=[3., 1.2])
    # Turned about the trailing edge without the center, the box would widen to other coarse lines.
    CENTER = .43

    def case_for(points_, alpha, region_, **geometry):
        case = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
        del case["boundary_layer"]
        case["freestream"]["angle_of_attack_deg"] = alpha
        case["geometry"] = dict(kind="airfoil_points", center=[CENTER, 0.], points=points_, wall_tag="wall",
                                nose_index=len(pts)//2, **geometry)
        case["grid"] = dict(cells=[100, 100], translation_fraction=[0, 0], refined_region=region_)
        case["domain"]["farfield"] = "free_air"
        case["reference"]["moment_origin"] = [pts[0][0]+CENTER, 0.]
        return case

    framed = case_for(pts, -4., region, frame="trailing_edge_bisector")
    (tmp_path/"framed").mkdir(), (tmp_path/"plain").mkdir()
    proc, framed_out = run(tmp_path/"framed", framed)
    if proc.returncode == 2:
        assert "TELLTALE_AMREX=ON" in proc.stderr, proc.stderr
        return
    assert proc.returncode == 0, proc.stderr
    solve, _ = solve_frame(framed, polygon(framed))   # the points turned, without the center
    spin = (solve[1]-solve[0])/(complex(*pts[1])-solve[0])
    pivot = solve[0]+CENTER
    corners = [pivot+(complex(x, y)-pivot)*spin for x in (-2.6, 3.) for y in (-1.2, 1.2)]
    box = dict(lower=[min(z.real for z in corners), min(z.imag for z in corners)],
               upper=[max(z.real for z in corners), max(z.imag for z in corners)])
    plain = case_for([[z.real, z.imag] for z in solve[:-1]], -4.+math.degrees(cmath.phase(spin)), box)
    proc, plain_out = run(tmp_path/"plain", plain)
    assert proc.returncode == 0, proc.stderr
    diagnostics = [json.loads((o/"diagnostics.json").read_text(encoding="utf-8")) for o in (framed_out, plain_out)]
    assert diagnostics[0]["refined_region_solved"] == diagnostics[1]["refined_region_solved"]
    solved = diagnostics[0]["refined_region_solved"]
    assert all(solved["lower"][d]-1e-12 <= box["lower"][d] and box["upper"][d] <= solved["upper"][d]+1e-12
               for d in (0, 1))
    assert diagnostics[0]["refined_cells"] == diagnostics[1]["refined_cells"]
    assert diagnostics[0]["interface_mass_imbalance"] < 1e-10
    loads = [json.loads((o/"result.json").read_text(encoding="utf-8"))["coefficients"] for o in (framed_out, plain_out)]
    for key in loads[1]:
        assert loads[0][key] == pytest.approx(loads[1][key], rel=1e-7, abs=1e-10), key


def tilted_plate(tilt=3.):
    """A 4% plate of chord 4 with a round nose and a wedge over its last fifth, tilted about its
    trailing edge by less than the wedge's half angle. Along its flat part the middles of its slices
    lie on one line."""
    import math
    import numpy as np
    upper = [complex(x, .1*(1-x)) for x in np.linspace(1, .8, 9)[1:]]
    upper += [complex(x, .02) for x in np.linspace(.8, .02, 32)[1:]]
    nose = [.02+.02*np.exp(1j*a) for a in np.linspace(math.pi/2, 3*math.pi/2, 17)[1:-1]]
    z = np.array([1+0j]+upper+nose+[p.conjugate() for p in reversed(upper)])
    z = 4*(z-1)*np.exp(1j*math.radians(tilt))+2
    pts = [[float(p.real), float(p.imag)] for p in z]
    pts[0][1] = 0.
    return pts, 1+len(upper)+len(nose)//2


def test_a_sheet_on_one_line_that_is_not_the_wake(tmp_path):
    """Five pieces of the sheet lie on the plate's line, which leaves the trailing edge at 3 degrees to
    the wake. The jump of each must still be moved onto the wake. Left on that line, it only changes
    the values the sheet gives the box, where the line and the wake leave it, but that moves the
    circulation by 0.06%: 0.10% from the uniform grid at the same placement, against 0.04%."""
    pts, nose = tilted_plate()
    region = dict(lower=[-2.6, -1.], upper=[2.8, 1.])
    for shift in (0., .37):
        circulation = []
        for name, cells, refined in (("uniform", 200, False), ("refined", 100, True)):
            case = json.loads((ROOT/"examples/airfoil.json").read_text(encoding="utf-8"))
            del case["boundary_layer"]
            case["geometry"] = dict(kind="airfoil_points", center=[0, 0], points=pts, wall_tag="wall", nose_index=nose)
            case["grid"] = dict(cells=[cells, cells], translation_fraction=[shift if refined else 2*shift, 0])
            if refined:
                case["grid"]["refined_region"] = region
            case["domain"]["farfield"] = "free_air"
            (tmp_path/f"{name}{shift}").mkdir()
            proc, out = run(tmp_path/f"{name}{shift}", case)
            if refined and proc.returncode == 2:
                assert "TELLTALE_AMREX=ON" in proc.stderr, proc.stderr
                return
            assert proc.returncode == 0, proc.stderr
            circulation.append(json.loads((out/"diagnostics.json").read_text(encoding="utf-8"))["circulation"])
        assert circulation[1] == pytest.approx(circulation[0], rel=6.5e-4)
