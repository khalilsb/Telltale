"""Test a mass-neutral endpoint-panel exchange alongside the two surface directions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
from pathlib import Path

import numpy as np

from endpoint_response import endpoint_trace, replay, target
from joint_correction import norms, polygon, read, records, run, state


def exchange(lengths, panel, peak_speed):
    """Positive speed on the preceding panel, balanced by the endpoint panel."""
    if not 0 < panel < len(lengths) or peak_speed <= 0:
        raise ValueError("expected an interior endpoint and a positive speed scale")
    pair = lengths[panel-1:panel+1]
    result = np.zeros_like(lengths, dtype=float)
    result[panel-1:panel+1] = np.array([1., -1.])*np.min(pair)*peak_speed/pair
    return result


def edge_field(source):
    return np.array([float(r["tangential_speed"]) for r in records(source/"surface.csv")])


def predict(verify, case, vertices, layer, lengths, wall, field, wall_modes, field_modes, points):
    edges = np.r_[0., lengths.cumsum()]
    candidates = []
    for start in range(0, len(points), 24):
        coeff = np.array(points[start:start+24])
        fields = field + coeff @ field_modes.T
        for v, march in zip(coeff, replay(verify,case,vertices,fields,layer), strict=True):
            speeds = target(march, edges)
            if speeds is None:
                continue
            metric = norms((speeds-wall-wall_modes@v)/case["freestream"]["speed"], lengths)
            candidates.append(dict(coefficients=v.tolist(), **metric))
    return candidates


def exchange_levels():
    magnitude = np.array([1/256, 1/128, 1/64, 1/32, 1/16, 1/8, 1/2, 1.])
    return np.r_[-magnitude[::-1], 0., magnitude]


def search(verify, case, vertices, layer, lengths, wall, field, wall_modes, field_modes, parent, panel):
    # The zero-exchange slice uses exactly the same two-surface coefficients.
    coarse = np.arange(-1., 1.01, 0.25)
    fine = np.array([-8,-4,-2,-1,0,1,2,4,8])/64
    xy = sorted(set(product(coarse, repeat=2)) | set(product(fine, repeat=2)))
    pair = slice(panel-1, panel+1)
    cap = max(abs(wall_modes[pair,2]))
    points = [(a,b,c) for a,b in xy for c in exchange_levels() if (a or b or c) and
              np.max(np.abs(wall_modes[pair] @ [a,b,c])) <= cap*(1+1e-12)]
    candidates = predict(verify,case,vertices,layer,lengths,wall,field,wall_modes,field_modes,points)
    summary = {}
    for label in ("two_surface","with_exchange"):
        pool = [t for t in candidates if label=="with_exchange" or t["coefficients"][2]==0.]
        descent = [t for t in pool if all(t[k]<parent[k] for k in ("rms","maximum"))]
        # Include the parent as the safe choice if no candidate improves both norms.
        best = min(descent, key=lambda t:t["rms"]) if descent else dict(coefficients=[0.,0.,0.], **parent)
        summary[label] = dict(complete=len(pool), improving=len(descent), best=best)
    best = summary["with_exchange"]["best"]
    if best["coefficients"][2] == 0.:
        matched = [t for t in candidates if t["coefficients"][:2] == best["coefficients"][:2]
                   and t["coefficients"][2] != 0.]
        if matched:
            summary["nonzero_at_selected_weights"] = min(matched, key=lambda t:t["rms"])
    return summary


def experiment(solve, verify, previous, out, location="lower-endpoint"):
    out.mkdir()
    source = previous/"joint-8-100"
    case = read(source.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    edges = np.r_[0., lengths.cumsum()]
    wall = np.array(case["wall_normal_speed"])
    field = edge_field(source)
    r, row = state(case,source,lengths,wall)
    assert row["complete_input"]
    parent = norms(r,lengths)
    layer = read(source/"boundary_layer.json")
    centers = edges[:-1]+lengths/2
    upper = centers < layer["stagnation_contour_arc"]
    # Upstream runs toward larger panel indices on the upper branch.
    if location == "upper-peak":
        panel = int(np.argmax(np.where(upper, abs(r), -1)))+1
        mode = 0
    else:
        panel = row["endpoint_panels"]["lower"]["last_valid"]
        mode = 1
    boundary, velocity = [], []
    for side in ("upper","lower"):
        paths = [previous/f"refit-{side}-{sign:+d}" for sign in (1,-1)]
        plus, minus = [np.array(read(p.with_suffix(".json"))["wall_normal_speed"]) for p in paths]
        np.testing.assert_allclose((plus+minus)/2, wall, rtol=1e-12, atol=1e-15)
        boundary.append((plus-minus)/2)
        velocity.append((edge_field(paths[0])-edge_field(paths[1]))/2)
    local = exchange(lengths, panel, max(abs(boundary[mode][panel-1:panel+1])))
    boundary.append(local)
    signed = []
    for sign in (1,-1):
        name = f"exchange-{sign:+d}"
        flow, _ = run(solve,out,case,vertices,name,(wall+sign*local).tolist())
        assert abs(flow["wall"]-row["applied_wall_flux"]) < 1e-12
        signed.append(edge_field(out/name))
    velocity.append((signed[0]-signed[1])/2)
    wm, fm = np.column_stack(boundary), np.column_stack(velocity)
    search_result = search(verify,case,vertices,layer,lengths,wall,field,wm,fm,parent,panel)
    report = dict(parent=parent, location=location, panel_pair=[panel-1,panel], panel_speed_cap=float(max(abs(local))),
                  upper_fraction_squared_residual=float((lengths[upper] @ r[upper]**2)/(lengths @ r**2)),
                  exchange_panel_flux=(-case["freestream"]["density"]*lengths*local)[panel-1:panel+1].tolist(),
                  search=search_result, trials={})

    def check(name, coeff, cfg):
        speeds = wall+wm@coeff
        run(solve,out,cfg,vertices,name,speeds.tolist())
        actual, result = state(cfg,out/name,lengths,speeds)
        result["coefficients"] = list(coeff)
        if result["complete_input"]:
            result["peak_panel"] = int(np.argmax(abs(actual)))
            result["endpoint"] = endpoint_trace(out/name,edges,cfg["freestream"]["density"],
                                                actual*cfg["freestream"]["speed"]+speeds)
        return result

    best = search_result["with_exchange"]["best"]["coefficients"]
    control = search_result["two_surface"]["best"]["coefficients"]
    cases = {"two-surface":control, "selected":best, "matched-no-exchange":[best[0],best[1],0.]}
    if "nonzero_at_selected_weights" in search_result:
        cases["matched-exchange-on"] = search_result["nonzero_at_selected_weights"]["coefficients"]
    for name, coeff in cases.items():
        report["trials"][name] = check(name,coeff,case)
    assert abs(report["trials"]["selected"]["applied_wall_flux"] -
               report["trials"]["matched-no-exchange"]["applied_wall_flux"]) < 1e-12
    tighter = dict(case, solver=dict(case["solver"]))
    for k in ("nonlinear_tolerance","mass_balance_tolerance"):
        tighter["solver"][k] /= 10
    for name, coeff in (("tight-parent",[0.,0.,0.]), ("tight-selected",best)):
        report["trials"][name] = check(name,coeff,tighter)
    (out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))


def plot(root, figure):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2,2, figsize=(9,6.2), layout="constrained", sharex=True)
    location = read(root/"centered"/"report.json").get("location","lower-endpoint")
    fig.suptitle("Mass-neutral exchange at the "+("upper mismatch peak" if location=="upper-peak" else "lower separation endpoint"))
    for col, placement in enumerate(("centered","shifted")):
        data = read(root/placement/"report.json")
        for ax, key, metric, title in zip(axes[:,col], ("residual_rms","residual_max"),
                                         ("rms","maximum"), ("RMS", "Maximum")):
            initial = data["parent"][metric]
            names = ("two-surface","selected","matched-no-exchange")
            changes = [100*(data["trials"][n][key]/initial-1) if data["trials"][n]["complete_input"] else np.nan
                       for n in names]
            ax.bar(range(3), changes, width=0.54, color=["#708e9e","#16655c","#ab6a3d"])
            predicted = [100*(data["search"][m]["best"][metric]/initial-1) for m in ("two_surface","with_exchange")]
            ax.scatter([0,1], predicted, marker="_", s=190, color="#252525", label="Predicted change", zorder=3)
            ax.axhline(0,color="0.35",lw=0.7)
            ax.set_axisbelow(True)
            ax.grid(axis="y", alpha=0.2)
            ax.set_ylabel(title+" change from parent (%)")
        axes[0,col].set_title(placement.capitalize()+" grid")
        axes[1,col].set_xticks([0,1,2], ["Best two\nsurfaces","Best with\nexchange","Same weights,\nexchange off"])
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc="outside lower center",frameon=False)
    figure.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(figure,dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve","verify","previous","out"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("--plot",type=Path)
    parser.add_argument("--location",choices=("lower-endpoint","upper-peak"),default="lower-endpoint")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(experiment,args.solve.resolve(),args.verify.resolve(),args.previous/p,args.out/p,args.location)
                for p in ("centered","shifted")]
        for job in jobs:
            job.result()
    if args.plot:
        plot(args.out,args.plot)
