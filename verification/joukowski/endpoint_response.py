"""Predict the endpoint flux by remarching the layer on a predicted edge velocity."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess

import numpy as np

from joint_correction import norms, polygon, read, records, run, state


def replay(verify, case, vertices, fields, layer):
    data = dict(vertices=[[z.real, z.imag] for z in vertices], fields=fields.tolist(),
                kinematic_viscosity=layer["kinematic_viscosity"], station_stride=layer["station_stride"])
    out = subprocess.run([verify, "--replay-edge"], input=json.dumps(data), text=True, capture_output=True, check=True)
    return json.loads(out.stdout)


def target(layer, edges):
    """Integrate the attached defect over each panel in its downstream orientation."""
    increment = np.zeros(len(edges)-1)
    for side, sign in (("upper", -1), ("lower", 1)):
        branch = layer[side]
        stations = branch["stations"]
        if branch["separated"] and stations[-1][2] is None:
            stations = stations[:-1]
        if len(stations)<2 or any(r[2] is None for r in stations):
            return None
        s, speed, thickness = np.array(stations).T
        arc = sign*(edges-layer["stagnation_arc"])
        increment += sign*np.diff(np.interp(arc, s, speed*thickness))
    return increment/np.diff(edges)


def endpoint_trace(path, edges, density, target_speed):
    rows = [r for r in records(path/"boundary_layer.csv") if r["branch"]=="lower" and r["displacement_thickness"]]
    arc = np.array([float(r["contour_arc"]) for r in rows])
    mass = np.array([density*float(r["edge_speed"])*float(r["displacement_thickness"]) for r in rows])
    panel = int(np.searchsorted(edges, arc[-1], side="right")-1)
    lengths = np.diff(edges)
    flux = -np.diff(np.interp(edges[panel-1:panel+2], arc, mass))
    np.testing.assert_allclose(flux, -density*lengths[panel-1:panel+1]*target_speed[panel-1:panel+1], atol=1e-13)
    return dict(panel=panel, stations=len(rows), fraction=(arc[-1]-edges[panel])/lengths[panel],
                terminal_ds=arc[-1]-arc[-2], terminal_defect_slope=(mass[-1]-mass[-2])/(arc[-1]-arc[-2]),
                terminal_defect_increment=mass[-1]-mass[-2], panel_cv_flux=flux.tolist())


def experiment(solve, verify, previous, output):
    output.mkdir()
    parent = previous/"joint-8-100"
    case = read(parent.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    edges = np.r_[0., lengths.cumsum()]
    scale = case["freestream"]["speed"]
    density = case["freestream"]["density"]
    metadata = read(parent/"boundary_layer.json")
    names = ["joint-8-100", "refit-upper-+1", "refit-upper--1", "refit-lower-+1", "refit-lower--1"]
    fields, boundary, residuals = [], [], []
    traces = {}
    for name in names:
        src = previous/name
        wall = np.array(read(src.with_suffix(".json"))["wall_normal_speed"])
        r, row = state(case, src, lengths, wall)
        assert row["complete_input"]
        fields.append([float(v["tangential_speed"]) for v in records(src/"surface.csv")])
        traces[name] = endpoint_trace(src, edges, density, r*scale+wall)
        boundary.append(wall)
        residuals.append(r)
    # All subsequent predictions use the parent and these four probes only.
    fields = np.array(fields)
    for i, layer in enumerate(replay(verify, case, vertices, fields, metadata)):
        direct = target(layer, edges)
        np.testing.assert_allclose(direct, residuals[i]*scale+boundary[i], rtol=1e-8, atol=1e-10)

    def columns(values):
        return np.column_stack(((values[1]-values[2])/2, (values[3]-values[4])/2))

    velocity_response, wall_response, residual_response = map(columns, (fields, boundary, residuals))
    grid = np.array([(a,b) for a in np.arange(-1., 1.01, 0.25) for b in np.arange(-1., 1.01, 0.25) if a and b])
    old = np.array(read(previous/"refit.json")["fitted_weights"])/(0.25/2**8)
    coeffs = np.vstack((old, grid))
    parents_norm = norms(residuals[0], lengths)
    def predict(points):
        models = []
        for start in range(0, len(points), 12):
            block = points[start:start+12]
            predicted_fields = fields[0]+block@velocity_response.T
            for coeff, layer in zip(block, replay(verify, case, vertices, predicted_fields, metadata), strict=True):
                speeds = boundary[0]+wall_response@coeff
                predicted_target = target(layer, edges)
                models.append(None if predicted_target is None else (predicted_target-speeds)/scale)
        return models

    def improves(vector):
        return vector is not None and all(v < parents_norm[k] for k,v in norms(vector, lengths).items())

    models = predict(coeffs)
    coarse_descent = sum(improves(v) for v in models[1:])
    if not coarse_descent:
        values = np.array([-8,-4,-2,-1,0,1,2,4,8])/64
        fine = np.array([(a,b) for a in values for b in values if a or b])
        coeffs = np.vstack((coeffs,fine))
        models.extend(predict(fine))
    viable = [i for i in range(1,len(models)) if models[i] is not None]
    descent = [i for i in viable if improves(models[i])]
    if not viable:
        raise ValueError("No complete predicted profile in the two-surface search")
    best = min(descent or viable, key=lambda i: norms(models[i], lengths)["rms"])
    # Reserve a mixed input distinct from the grid-selected optimum.
    fixed = next(i for i,c in enumerate(coeffs) if i and i!=best and tuple(c) in ((-0.5,0.5), (0.5,-0.5)))
    report = dict(parent=parents_norm, traces=traces, coarse_points=len(grid), coarse_descent=coarse_descent,
                  grid_points=len(models)-1, predicted_joint_descent=len(descent), trials={})
    chosen = (("archived-refit",0), ("mixed-check",fixed), ("selected",best))
    for name,i in chosen:
        coeff = coeffs[i]
        speeds = boundary[0]+wall_response@coeff
        if name == "archived-refit":
            src = previous/"refit-joint"
            np.testing.assert_allclose(speeds, read(src.with_suffix(".json"))["wall_normal_speed"], atol=1e-14)
        else:
            run(solve, output, case, vertices, name, speeds.tolist())
            src = output/name
        actual, row = state(case, src, lengths, speeds)
        linear = residuals[0]+residual_response@coeff
        prediction = models[i]
        trial = dict(coefficients=coeff.tolist(), linear=norms(linear,lengths), measured=row,
                     remarched=norms(prediction,lengths) if prediction is not None else None)
        if row["complete_input"]:
            trial["linear_vector_error"] = norms(linear-actual, lengths)
            if prediction is not None:
                trial["remarched_vector_error"] = norms(prediction-actual, lengths)
            traces[name] = endpoint_trace(src, edges, density, actual*scale+speeds)
        report["trials"][name] = trial
    # Compare the selected input with its own tighter-tolerance parent.
    settings = dict(case["solver"])
    for key in ("nonlinear_tolerance","mass_balance_tolerance"):
        settings[key] /= 10
    tighter = dict(case, solver=settings)
    report["tighter"] = {}
    for name,speeds in (("parent",boundary[0]), ("selected",boundary[0]+wall_response@coeffs[best])):
        src = "tight-"+name
        run(solve, output, tighter, vertices, src, speeds.tolist())
        _, report["tighter"][name] = state(tighter, output/src, lengths, speeds)
    (output/"report.json").write_text(json.dumps(report, indent=2, allow_nan=False))


def plot(root, figure):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3,2, figsize=(9,8.2), sharey="row", layout="constrained")
    fig.suptitle("Lower-surface separation and coupled residual prediction")
    for col, p in enumerate(("centered","shifted")):
        report = read(root/p/"report.json")
        traces = report["traces"]
        states = [traces[n] for n in ("refit-lower--1","joint-8-100","refit-lower-+1")]
        x = np.arange(3)
        axes[0,col].plot(x,[t["fraction"] for t in states],".-",color="#17645f",ms=9)
        axes[0,col].set_title(p.capitalize()+" grid")
        axes[0,col].set_ylim(0.47,0.72)
        for j,color,label in ((0,"#7997ae","Preceding panel"),(1,"#17645f","Endpoint panel")):
            axes[1,col].bar(x+(j-0.5)*0.36, [1e4*t["panel_cv_flux"][j] for t in states],
                            width=0.36,color=color,label=label)
        for ax in axes[:2,col]:
            ax.set_xticks(x,["Negative probe","Parent","Positive probe"])
        trials = list(report["trials"].values())
        for j,color,key,label in ((0,"#ad6234","linear_vector_error","Direct residual fit"),
                                  (1,"#17645f","remarched_vector_error","Velocity fit + BL march")):
            axes[2,col].bar(x+(j-0.5)*0.36, [t[key]["rms"] if key in t else np.nan for t in trials],
                            width=0.36,color=color,label=label)
        axes[2,col].set_yscale("log")
        axes[2,col].set_xticks(x,["Prior refit","Mixed trial","Selected trial"])
        for ax in axes[:,col]:
            ax.grid(axis="y",alpha=0.18)
            ax.set_axisbelow(True)
    axes[0,0].set_ylabel("Fraction along endpoint panel")
    axes[1,0].set_ylabel("Integrated wall flux × 10⁴")
    axes[2,0].set_ylabel("RMS prediction error / $U_\\infty$")
    for ax in axes[1:,0]:
        ax.legend(fontsize=8, frameon=False)
    figure.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(figure,dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve", "verify", "previous", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--plot",type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(experiment, args.solve.resolve(), args.verify.resolve(), args.previous/p, args.out/p)
                for p in ("centered","shifted")]
        for job in jobs:
            job.result()
    if args.plot:
        plot(args.out, args.plot)
