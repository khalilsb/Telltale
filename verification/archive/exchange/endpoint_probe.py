"""Replay gap-producing updates with a conservative local averaging control."""
import argparse
import json
import math
from pathlib import Path
import subprocess

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow.airfoil import polygon, run
from relaxation import evaluate
from aeroflow.wall_transfer import panel_normal_speeds
from aeroflow.airfoil import records


def continuation_delta(verify, old, case, lengths, layer, width):
    """Integrated flux correction from the lower branch's last usable secant."""
    branch = [r for r in records(old/"boundary_layer.csv") if r["branch"]=="lower"]
    if not branch[-1]["displacement_thickness"]:
        branch.pop()
    assert len(branch)>=2 and all(r["displacement_thickness"] for r in branch)
    rho = case["freestream"]["density"]
    s = [float(r["s"]) for r in branch[-2:]]
    defect = [rho*float(r["edge_speed"])*float(r["displacement_thickness"]) for r in branch[-2:]]
    contour = np.r_[0.,np.cumsum(lengths)]
    stag = layer["stagnation_contour_arc"]
    downstream = contour-stag
    edges = np.r_[s[0],downstream[downstream>s[0]]]
    item = dict(stations=s,defect=defect,face_edges=edges.tolist(),plateau_start=s[-1]+width,plateau_defect=defect[-1])
    out = subprocess.run([verify,"--endpoint-flux"],input=json.dumps([item]),text=True,capture_output=True,check=True)
    flux, = json.loads(out.stdout)
    cutoff = -np.diff(np.interp(edges,s,defect))
    owners = np.searchsorted(contour,stag+(edges[:-1]+edges[1:])/2,side="right")-1
    correction = np.zeros_like(lengths)
    np.add.at(correction,owners,np.asarray(flux)-cutoff)
    assert abs(sum(correction))<1e-12
    return -correction/(rho*lengths)


def lower_branch(source):
    return [r for r in records(source/"boundary_layer.csv") if r["branch"] == "lower"]


def gap_window(old, raw, lengths, radius):
    rows = lower_branch(raw)
    i = next(i for i, row in enumerate(rows[1:-1], 1) if not row["displacement_thickness"])
    start, end = (float(row["contour_arc"]) for row in rows[i-1:i+1])
    previous = lower_branch(old)
    last = max(float(row["contour_arc"]) for row in previous if row["displacement_thickness"])
    edges = np.cumsum(lengths)
    centers = edges - lengths/2
    window = (abs(centers - (start+end)/2) <= radius) & (edges <= last+1e-12)
    window &= (edges-lengths >= float(previous[0]["contour_arc"]))
    return window, end


def experiment(exe, study, root, verify=None, width_cells=2, gap_radius_cells=None):
    report = []
    for checkpoint in sorted(study.glob("*/weight-*.json")):
        chain = json.loads(checkpoint.read_text())
        if chain["status"] != "incomplete_displacement":
            continue
        weight = chain["weight"]
        before, after = chain["history"][-2:]
        k = before["iteration"]
        prefix = f"w{round(100*weight):02d}-i"
        path = checkpoint.parent
        old = path/(f"{prefix}{k:02d}" if k else "unforced")
        raw = path/f"{prefix}{k+1:02d}"
        case = json.loads((path/"unforced.json").read_text())
        vertices = polygon(case)
        lengths = np.abs(np.diff(vertices))
        applied = np.array(json.loads(old.with_suffix(".json").read_text()).get("wall_normal_speed", np.zeros_like(lengths)))
        raw_speeds = np.array(json.loads(raw.with_suffix(".json").read_text())["wall_normal_speed"])
        target, _ = panel_normal_speeds(case, old, lengths)
        increment = raw_speeds-applied
        assert np.allclose(increment, weight*(target-applied), atol=1e-13, rtol=1e-12)
        layer = json.loads((old/"boundary_layer.json").read_text())
        endpoint = layer["stagnation_contour_arc"]+layer["lower"]["end_s"]
        h = (case["domain"]["upper"][0]-case["domain"]["lower"][0])/case["grid"]["cells"][0]
        window = abs(np.cumsum(lengths)-0.5*lengths-endpoint) <= h
        changed = raw_speeds.copy()
        if verify is None:
            radius = h if gap_radius_cells is None else gap_radius_cells*h
            if gap_radius_cells is not None:
                window, gap_arc = gap_window(old, raw, lengths, radius)
            assert window.sum() >= 2
            mean = float(np.average(increment[window],weights=lengths[window]))
            changed[window] = applied[window]+mean
            control = dict(window_panels=int(window.sum()),window_arc_half_width_over_c=radius/case["reference"]["length"])
            if gap_radius_cells is not None:
                indices = np.flatnonzero(window)
                control.update(gap_contour_arc=gap_arc, first_panel=int(indices[0]), last_panel=int(indices[-1]))
        else:
            changed += weight*continuation_delta(verify,old,case,lengths,layer,width_cells*h)
            control = dict(bridge_width_over_c=width_cells*h/case["reference"]["length"],
                           affected_panels=int(np.count_nonzero(abs(changed-raw_speeds)>1e-12)))
        assert abs(lengths@(changed-raw_speeds)) < 1e-13
        name = f"{path.name}-{checkpoint.stem}"
        flow, _ = run(exe, root, case, vertices, name, changed.tolist())
        trial_target, trial = evaluate(case, root/name, lengths, changed, flow)
        assert math.isclose(flow["wall"],after["applied_wall_flux"],abs_tol=1e-12)
        if gap_radius_cells is not None and trial["complete_input"]:
            # Resume the original relaxation rule to test persistence.
            resumed = changed + weight*(trial_target-changed)
            resumed_name = name+"-next"
            next_flow, _ = run(exe, root, case, vertices, resumed_name, resumed.tolist())
            _, control["next_update"] = evaluate(case, root/resumed_name, lengths, resumed, next_flow)
        if verify is not None:
            # evaluate() measures mismatch against the cutoff target. These
            # one-step replays only compare coverage, loads and conservation.
            trial.pop("residual_max")
            trial.pop("residual_rms")
        label = "averaged" if verify is None else "continued"
        report.append(dict(placement=path.name,weight=weight,update=k+1, **control,
                           previous_lower_s_over_c=before["branches"]["lower"]["end_s_over_c"],
                           raw=after, **{label:trial}))
    (root/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("study",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--continuation-verify",type=Path,help="use the native cubic bridge from aero-verify")
    mode.add_argument("--gap-radius-cells",type=float,help="average the increment around the first raw interior gap, within the previous attached interval")
    parser.add_argument("--width-cells",type=float,default=2)
    args = parser.parse_args()
    if not math.isfinite(args.width_cells) or args.width_cells<=0:
        parser.error("--width-cells must be positive and finite")
    if args.gap_radius_cells is not None and not (math.isfinite(args.gap_radius_cells) and args.gap_radius_cells>0):
        parser.error("--gap-radius-cells must be positive and finite")
    args.out.mkdir(parents=True)
    experiment(args.executable.resolve(),args.study,args.out,args.continuation_verify,args.width_cells,args.gap_radius_cells)
