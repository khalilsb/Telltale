"""Hold the surface weights fixed while varying two conservative panel exchanges."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
from pathlib import Path

import numpy as np

from panel_exchange import edge_field, exchange, exchange_levels, predict
from joint_correction import norms, polygon, read, run, state
from relaxation import measure_change


MAX_UPDATES = 40


def refine(solve, verify, case, vertices, lengths, wm, fm, out, first, steps=MAX_UPDATES, prefix="refine"):
    """Recenter the four fixed response directions after each verified improvement."""
    name = first
    history, trials = [], []
    status = "iteration_limit"
    stable = 0
    directions = np.array([d for d in product((-1.,0.,1.),repeat=4) if 1<=np.count_nonzero(d)<=2])
    points = np.vstack([directions*2.**i for i in range(-6,4)])
    for iteration in range(steps+1):
        source = out/name
        applied = np.array(read(source.with_suffix(".json"))["wall_normal_speed"])
        residual, row = state(case,source,lengths,applied)
        if not row["complete_input"]:
            raise ValueError("Expected a complete accepted profile")
        if history:
            stable = stable+1 if measure_change(history[-1],row) else 0
        history.append(dict(row,source=name,peak_panel=int(np.argmax(abs(residual)))))
        if stable >= 3:
            status = "converged"
            break
        if iteration == steps:
            break
        # Poll each axis and each signed pair at several amplitudes. Keep the
        # search local to the current solution, including after a rejected trial.
        candidates = predict(verify,case,vertices,read(source/"boundary_layer.json"),lengths,
                             applied,edge_field(source),wm,fm,points)
        current = norms(residual,lengths)
        improving = [c for c in candidates if all(c[k]<current[k] for k in current)]
        if not improving:
            status = "no_predicted_decrease"
            break
        for attempt, candidate in enumerate(sorted(improving,key=lambda t:t["rms"])[:3]):
            coeff = np.array(candidate["coefficients"])
            speeds = applied+wm@coeff
            trial = f"{prefix}-{iteration+1:02d}-{attempt}"
            run(solve,out,case,vertices,trial,speeds.tolist())
            actual, data = state(case,out/trial,lengths,speeds)
            measured = norms(actual,lengths) if data["complete_input"] else None
            accepted = measured is not None and all(measured[k]<current[k] for k in current)
            trials.append(dict(source=trial,parent=name,predicted=candidate,measured=measured,accepted=accepted))
            if accepted:
                name = trial
                break
        else:
            status = "native_check_failed"
            break
    return dict(status=status, history=history, trials=trials)


def move_peak(solve, verify, case, vertices, lengths, wm, fm, out, prior):
    """Keep both surface responses and the lower pair, remeasure the upper pair."""
    last = prior["history"][-1]
    peak = last["peak_panel"]
    if peak == np.flatnonzero(wm[:,3])[0]:
        return None
    src = out/last["source"]
    centers = lengths.cumsum()-lengths/2
    if peak+1 >= len(lengths) or centers[peak+1] >= read(src/"boundary_layer.json")["stagnation_contour_arc"]:
        return None
    wall = np.array(read(src.with_suffix(".json"))["wall_normal_speed"])
    mode = exchange(lengths,peak+1,np.max(abs(wm[:,3])))
    fields = []
    for sign in (1,-1):
        name = f"moved-probe-{sign:+d}"
        flow, _ = run(solve,out,case,vertices,name,(wall+sign*mode).tolist())
        assert abs(flow["wall"]-last["applied_wall_flux"]) < 1e-12
        fields.append(edge_field(out/name))
    moved_wall = np.column_stack((wm[:,:3],mode))
    moved_field = np.column_stack((fm[:,:3],(fields[0]-fields[1])/2))
    remaining = MAX_UPDATES-(len(prior["history"])-1)
    if remaining <= 0:
        return None
    return refine(solve,verify,case,vertices,lengths,moved_wall,moved_field,out,last["source"],remaining,"moved")


def check_penultimate(solve, out, report):
    history = report["refinement"]["history"]
    if report.get("moved_peak"):
        history = history + report["moved_peak"]["history"][1:]
    if len(history)<2:
        return
    tighter = read(out/"tight-final.json")
    vertices = polygon(tighter)
    lengths = np.abs(np.diff(vertices))
    previous = read(out/(history[-2]["source"]+".json"))
    speeds = previous["wall_normal_speed"]
    run(solve,out,tighter,vertices,"tight-previous",speeds)
    _, report["tight_previous"] = state(tighter,out/"tight-previous",lengths,np.array(speeds))


def experiment(solve, verify, previous, lower, upper, out):
    out.mkdir()
    source = previous/"joint-8-100"
    case = read(source.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    wall = np.array(case["wall_normal_speed"])
    residual, initial = state(case, source, lengths, wall)
    assert initial["complete_input"]
    parent = norms(residual, lengths)
    reports = [read(d/"report.json") for d in (lower,upper)]
    for report, location in zip(reports, ("lower-endpoint", "upper-peak")):
        if report.get("location","lower-endpoint") != location or report["parent"] != parent:
            raise ValueError("Expected lower and upper exchange reports for the same parent")
    wall_modes, field_modes = [], []
    for root, prefix in ((previous,"refit-upper"), (previous,"refit-lower"),
                         (lower,"exchange"), (upper,"exchange")):
        paths = [root/f"{prefix}-{s:+d}" for s in (1,-1)]
        plus, minus = [np.array(read(p.with_suffix(".json"))["wall_normal_speed"]) for p in paths]
        np.testing.assert_allclose((plus+minus)/2,wall,atol=1e-15,rtol=1e-12)
        wall_modes.append((plus-minus)/2)
        field_modes.append((edge_field(paths[0])-edge_field(paths[1]))/2)
    wm, fm = np.column_stack(wall_modes), np.column_stack(field_modes)
    np.testing.assert_allclose(lengths@wm[:,2:],0.,atol=1e-16)
    coefficients = {tuple(report["search"][key]["best"]["coefficients"][:2])
                    for report in reports for key in ("two_surface","with_exchange")}
    points = []
    for pair, a, b in product(sorted(coefficients),exchange_levels(),exchange_levels()):
        v = [*pair,a,b]
        if all(max(abs(wm[r["panel_pair"]]@v)) <= r["panel_speed_cap"]*(1+1e-12) for r in reports):
            points.append(v)
    def predict_points(values):
        return predict(verify,case,vertices,read(source/"boundary_layer.json"),lengths,wall,
                       edge_field(source),wm,fm,values)

    def select(candidates):
        viable = [c for c in candidates if c["maximum"]<parent["maximum"] and c["rms"]<parent["rms"]]
        return min(viable,key=lambda c:c["rms"]) if viable else None

    candidates = predict_points(points)
    best = select(candidates)
    if best is None:
        raise ValueError("No candidate reduced both predicted residual norms")
    direction = np.array(best["coefficients"])
    factors = [1,2,4,8,16,32,64]
    scan = predict_points([direction*f for f in factors])
    scaled = select(scan)
    report = dict(parent=parent, surface_pairs=sorted(coefficients), screened=len(points), complete=len(candidates),
                  bounded=best, scale_trials=scan, factors=factors, scaled=scaled, trials={})
    def check(name, coeff, cfg):
        applied = wall+wm@coeff
        expected = -cfg["freestream"]["density"]*(lengths@(wall+wm[:,:2]@coeff[:2]))
        flow, _ = run(solve,out,cfg,vertices,name,applied.tolist())
        assert abs(expected-flow["wall"]) < 1e-12
        actual, row = state(cfg,out/name,lengths,applied)
        if row["complete_input"]:
            row["peak_panel"] = int(np.argmax(abs(actual)))
        row["coefficients"] = list(coeff)
        row["exchange_net_flux"] = float(flow["wall"]-expected)
        report["trials"][name] = row

    for label,keep_lower,keep_upper in (("neither",0,0),("lower",1,0),("upper",0,1),("both",1,1)):
        check(label,direction*[1,1,keep_lower,keep_upper],case)
    # The expanded search deliberately goes beyond the probe amplitudes.
    # Verify its selected point and the next larger step independently.
    scale = int(round(max(abs(np.array(scaled["coefficients"])))/max(abs(direction))))
    report["selected_factor"] = scale
    if scale>1:
        check("expanded",direction*scale,case)
    if scale<factors[-1]:
        check("next-larger",direction*(2*scale),case)
    tighter = dict(case,solver=dict(case["solver"]))
    for key in ("nonlinear_tolerance","mass_balance_tolerance"):
        tighter["solver"][key] /= 10
    check("tight-parent",np.zeros(4),tighter)
    check("tight-selected",direction*scale,tighter)
    first = "expanded" if scale>1 else "both"
    trial = report["trials"][first]
    if trial["complete_input"] and trial["residual_max"]<parent["maximum"] and trial["residual_rms"]<parent["rms"]:
        report["refinement"] = refine(solve,verify,case,vertices,lengths,wm,fm,out,first)
        if report["refinement"]["status"] == "no_predicted_decrease":
            report["moved_peak"] = move_peak(solve,verify,case,vertices,lengths,wm,fm,out,report["refinement"])
        final = report.get("moved_peak") or report["refinement"]
        last = final["history"][-1]["source"]
        final_speeds = np.array(read(out/f"{last}.json")["wall_normal_speed"])
        run(solve,out,tighter,vertices,"tight-final",final_speeds.tolist())
        _, report["tight_final"] = state(tighter,out/"tight-final",lengths,final_speeds)
        check_penultimate(solve,out,report)
    (out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))


def plot(root, figure):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3,2,figsize=(9.6,8.5),layout="constrained")
    fig.suptitle("Mass-neutral panel exchanges on the 5° Joukowski airfoil")
    for col,placement in enumerate(("centered","shifted")):
        report = read(root/placement/"report.json")
        parent = report["parent"]
        trials = report["trials"]
        history = report.get("refinement",{}).get("history",[])
        if report.get("moved_peak"):
            axes[2,col].axvline(len(history)-1,ls=":",lw=1.2,color="0.3",label="Upper pair moved")
            axes[2,col].legend(loc="best",fontsize=8,frameon=False)
            history = history+report["moved_peak"]["history"][1:]
        axes[0,col].set_title(placement.capitalize()+" grid")
        for j,(key,metric,label,color) in enumerate((("residual_rms","rms","RMS","#16655c"),
                                                    ("residual_max","maximum","Maximum","#a9522b"))):
            def reduction(row):
                return 100*(1-row[key]/parent[metric]) if row["complete_input"] else np.nan

            controls = [reduction(trials[n]) for n in ("neither","lower","upper","both")]
            axes[0,col].bar(np.arange(4)+(j-0.5)*0.35,controls,width=0.35,label=label,color=color)
            scale = report["selected_factor"]
            multipliers = [1.]
            checks = [reduction(trials["both"])]
            if "expanded" in trials:
                multipliers.append(scale)
                checks.append(reduction(trials["expanded"]))
            if "next-larger" in trials:
                multipliers.append(2*scale)
                checks.append(reduction(trials["next-larger"]))
            base_coeff = np.array(report["bounded"]["coefficients"])
            peak = np.argmax(abs(base_coeff))
            factors = [t["coefficients"][peak]/base_coeff[peak] for t in report["scale_trials"]]
            predicted = [100*(1-t[metric]/parent[metric]) for t in report["scale_trials"]]
            axes[1,col].plot(factors,predicted,"--",color=color,lw=1.4)
            axes[1,col].scatter(multipliers,checks,s=36,color=color,zorder=3)
            axes[2,col].plot(range(len(history)),[reduction(row) for row in history],".-",color=color,ms=8)
        axes[0,col].set_xticks(range(4),["Neither","Lower","Upper","Both"])
        axes[0,col].set_xlabel("Exchange enabled at fixed surface weights")
        axes[1,col].set_xscale("log",base=2)
        axes[1,col].set_xticks(report["factors"],[str(f) for f in report["factors"]])
        axes[1,col].set_yscale("symlog",linthresh=0.2)
        axes[1,col].set_xlabel("Step multiplier · dashed prediction, dots native solve")
        axes[2,col].set_xlabel("Accepted updates after the selected step")
        axes[2,col].xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=8,integer=True))
        for ax in axes[:,col]:
            ax.axhline(0,color="0.4",lw=0.7)
            ax.grid(axis="y",alpha=0.18)
            ax.set_axisbelow(True)
    for ax in axes[:,0]:
        ax.set_ylabel("Mismatch reduction (%)")
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc="outside lower center",ncol=2,frameon=False)
    figure.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(figure,dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve","verify","previous","lower","upper","out"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("--plot",type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(experiment,args.solve.resolve(),args.verify.resolve(),args.previous/p,
                            args.lower/p,args.upper/p,args.out/p) for p in ("centered","shifted")]
        for job in jobs:
            job.result()
    if args.plot:
        plot(args.out,args.plot)
