"""Compare the upper peak pair with distributed conservative wall updates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from joint_correction import norms, polygon, read, run, state
from panel_exchange import edge_field, exchange, predict


def patch_modes(lengths, residual, first, stop, cap):
    """Keep the peak pair and divide each remaining upper arc into thirds."""
    if not 0 <= first < stop <= len(lengths):
        raise ValueError("Invalid attached panel range")
    peak = first + int(np.argmax(abs(residual[first:stop])))
    if peak+1 >= stop:
        raise ValueError("The peak needs an attached upstream neighbor")
    modes = [exchange(lengths, peak+1, cap)]
    centers = lengths.cumsum()-lengths/2
    for left, right in ((first,peak), (peak+2,stop)):
        if right-left < 2:
            continue
        cuts = np.linspace(centers[left]-lengths[left]/2, centers[right-1]+lengths[right-1]/2, 4)
        for start, end in zip(np.searchsorted(centers,cuts[:-1]), np.searchsorted(centers,cuts[1:])):
            if end-start < 2:
                continue
            patch = residual[start:end]
            centered = patch-np.average(patch,weights=lengths[start:end])
            amplitude = np.max(abs(centered))
            if amplitude < 1e-14:
                continue
            mode = np.zeros_like(lengths, dtype=float)
            mode[start:end] = cap*centered/amplitude
            modes.append(mode)
    matrix = np.column_stack(modes)
    assert np.all(np.count_nonzero(matrix,axis=1)<=1)
    np.testing.assert_allclose(lengths@matrix,0.,atol=1e-15)
    return matrix


def match_budget(modes, lengths, coefficients):
    """Scale down to the length-weighted RMS speed of a full peak pair."""
    speed = norms(modes@coefficients, lengths)["rms"]
    limit = norms(modes[:, 0], lengths)["rms"]
    return np.asarray(coefficients)*min(1., limit/speed) if speed else np.zeros_like(coefficients)


def experiment(solve, verify, previous, out):
    out.mkdir()
    previous_report = read(previous/"report.json")
    last = (previous_report.get("moved_peak") or previous_report["refinement"])["history"][-1]
    source = previous/last["source"]
    case = read(source.with_suffix(".json"))
    vertices = polygon(case)
    lengths = np.abs(np.diff(vertices))
    wall = np.array(case["wall_normal_speed"])
    residual, parent = state(case, source, lengths, wall)
    assert parent["complete_input"]
    layer = read(source/"boundary_layer.json")
    first = parent["endpoint_panels"]["upper"]["last_valid"]
    stop = int(np.searchsorted(lengths.cumsum(), layer["stagnation_contour_arc"], side="right"))
    cap = 0.01*max(abs(residual[first:stop]))*case["freestream"]["speed"]
    modes = patch_modes(lengths,residual,first,stop,cap)
    fields = []
    patches = []
    for j,mode in enumerate(modes.T):
        indices = np.flatnonzero(mode)
        patches.append([int(indices[0]),int(indices[-1])])
        pair = []
        for sign in (1,-1):
            name = f"probe-{j}-{sign:+d}"
            flow, _ = run(solve,out,case,vertices,name,(wall+sign*mode).tolist())
            assert abs(flow["wall"]-parent["applied_wall_flux"]) < 1e-12
            pair.append(edge_field(out/name))
        fields.append((pair[0]-pair[1])/2)
    field_modes = np.column_stack(fields)
    field = edge_field(source)
    initial = norms(residual,lengths)

    def screen(points):
        return predict(verify,case,vertices,layer,lengths,wall,field,modes,field_modes,points)

    levels = np.r_[0.,2.**np.arange(-8,1)]
    levels = np.r_[-levels[:0:-1],levels]
    zero = np.zeros(len(fields))
    base = dict(coefficients=zero.tolist(),**initial)
    def sweep(start, indices):
        best = start
        for j in indices:
            points = np.tile(best["coefficients"],(len(levels),1))
            points[:,j] = levels
            options = screen(points)
            feasible = [t for t in options if t["maximum"]<initial["maximum"] and t["rms"]<best["rms"]]
            if feasible:
                best = min(feasible,key=lambda t:t["rms"])
        return best

    single = sweep(base,[0])
    distributed = single
    for _ in range(4):
        new = sweep(distributed,[*range(1,len(fields)),0])
        if new == distributed:
            break
        distributed = new
    # Hold the six other patch amplitudes fixed and vary the peak pair to
    # maximize the smaller fractional decrease, instead of ranking by RMS.
    points = np.tile(distributed["coefficients"], (len(levels), 1))
    points[:,0] = levels
    def score(t):
        return min(1-t[k]/initial[k] for k in ("maximum","rms"))

    balanced = max([base, *screen(points)], key=score)
    full_pair = zero.copy()
    full_pair[0] = 1.
    pair, matched = screen([full_pair, match_budget(modes, lengths, balanced["coefficients"])])
    support = np.any(modes != 0, axis=1)
    energy = lengths*residual**2
    report = dict(parent=parent,source=source.name,cap=cap,patches=patches,
                  squared_fraction=float(energy[support].sum()/energy.sum()),trials={})

    def check(name, cfg, choice):
        applied = wall+modes@choice["coefficients"]
        assert max(abs(applied-wall)) <= cap*(1+1e-12)
        flow, _ = run(solve,out,cfg,vertices,name,applied.tolist())
        assert abs(flow["wall"]-parent["applied_wall_flux"]) < 1e-12
        actual, row = state(cfg,out/name,lengths,applied)
        if row["complete_input"]:
            row["peak_panel"] = int(np.argmax(abs(actual)))
        report["trials"][name] = dict(predicted=choice,measured=row,
                                      wall_change=norms(applied-wall,lengths))

    choices = {"single":single, "distributed":distributed, "pair":pair,
               "balanced":balanced, "matched":matched}
    tighter = dict(case,solver=dict(case["solver"]))
    for key in ("nonlinear_tolerance","mass_balance_tolerance"):
        tighter["solver"][key] /= 10
    check("tight-parent",tighter,base)
    for name, choice in choices.items():
        check(name,case,choice)
        check("tight-"+name,tighter,choice)
    (out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))


def plot(previous, root, figure):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 2, figsize=(10.8, 8.3), layout="constrained", sharey="row",
                            height_ratios=[1, 1, 1.25])
    fig.suptitle("Conservative corrections along the attached upper surface", weight="bold")
    styles = [("pair", "#ad5125", "Peak pair"), ("matched", "#5181b4", "Balanced at pair RMS"),
              ("distributed", "#8e71a1", "RMS priority"), ("balanced", "#087569", "Balanced")]
    for col, placement in enumerate(("centered", "shifted")):
        directory = root/placement
        report = read(directory/"report.json")
        source = previous/placement/report["source"]
        case = read(source.with_suffix(".json"))
        lengths = np.abs(np.diff(polygon(case)))
        chord = case["reference"]["length"]
        stag = read(source/"boundary_layer.json")["stagnation_contour_arc"]
        s = (stag-lengths.cumsum()+lengths/2)/chord
        wall = np.array(case["wall_normal_speed"])
        residual, _ = state(case, source, lengths, wall)
        top, middle, lower = axes[:,col]
        top.set_title(placement.capitalize()+" grid")
        first = min(a for a,b in report["patches"])
        stop = max(b for a,b in report["patches"])+1
        span = slice(first, stop)
        top.plot(s[span], residual[span], color="#263e51", lw=1.3)
        for ax in (top,middle):
            ax.set_xlim(0,0.185)
            ax.axhline(0,color="0.8",lw=0.5,zorder=0)
            for _,b in report["patches"]:
                ax.axvline(s[b]-0.5*lengths[b]/chord, color="0.78", lw=0.8, zorder=0)
        for i,(name, color, label) in enumerate(styles):
            change = np.array(read(directory/f"{name}.json")["wall_normal_speed"])-wall
            if name == "pair":
                pair = np.flatnonzero(change)
                middle.scatter(s[pair],change[pair]/report["cap"],color=color,s=24,zorder=4)
            elif name == "balanced":
                middle.plot(s[span],change[span]/report["cap"],color=color,lw=1.4)
            row = report["trials"][name]["measured"]
            values = [100*(1-row[k]/report["parent"][k]) for k in ("residual_max","residual_rms")]
            bars = lower.bar(np.arange(2)+(i-1.5)*0.22,values,width=0.2,color=color,label=label)
            lower.bar_label(bars,fmt="%.3g",padding=3,fontsize=8)
        middle.set_xlabel("Distance from initial stagnation point, s/c")
        lower.set_xticks([0,1],["Maximum","RMS"])
        lower.axhline(0,lw=0.7,color="0.4")
        lower.margins(y=0.17)
        for ax in (top,middle,lower):
            ax.spines[["right","top"]].set_visible(False)
    axes[0,0].set_ylabel("Initial mismatch / $U_\\infty$")
    axes[1,0].set_ylabel("Wall-speed change / cap")
    axes[2,0].set_ylabel("Mismatch reduction (%)")
    fig.legend(*axes[2,0].get_legend_handles_labels(),loc="outside lower center",ncol=4,frameon=False)
    figure.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(figure,dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve","verify","previous","out"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("--plot",type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(experiment,args.solve.resolve(),args.verify.resolve(),args.previous/p,args.out/p)
                for p in ("centered","shifted")]
        for job in jobs:
            job.result()
    if args.plot:
        plot(args.previous,args.out,args.plot)
