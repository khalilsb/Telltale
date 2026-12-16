"""Exercise fixed-trip feedback with separate raw and filtered residuals."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import polygon, run
from aeroflow.airfoil import baseline
from aeroflow.wall_transfer import transfer


def wall_targets(verify,case,directory,lengths,width):
    """Filter in branch coordinates, keeping both pieces of a cut stagnation panel."""
    pieces,coverage = transfer(case,directory)
    rho = case["freestream"]["density"]
    raw,filtered = np.zeros((2,len(lengths)))
    for side in ("upper","lower"):
        assert coverage[side]["patches"]==1 and not coverage[side]["missing_stations"]
        branch = [p for p in pieces if p["branch"]==side]
        panels = np.array([p["panel"] for p in branch])
        ds = np.array([p["s1"]-p["s0"] for p in branch])
        # Combine Cartesian subfaces on each panel before applying the filter.
        start = np.r_[0,1+np.flatnonzero(np.diff(panels))]
        size = np.add.reduceat(ds,start)
        volume = np.add.reduceat(np.array([-p["cv_flux"]/rho for p in branch]),start)
        np.add.at(raw,panels[start],volume)
        if width>0:
            data = dict(lengths=size.tolist(),increment=(volume/size).tolist(),width=width)
            proc = subprocess.run([verify,"--smooth-wall-increment"],input=json.dumps(data),
                                  capture_output=True,text=True,check=True)
            smoothed = size*np.array(json.loads(proc.stdout))
        else:
            smoothed = volume
        assert abs(rho*sum(smoothed)+coverage[side]["cv_flux"]) < 1e-12
        np.add.at(filtered,panels[start],smoothed)
    wake = json.loads((directory/"viscous_wake.json").read_text())
    assert abs(rho*sum(filtered)-wake["inlet"]["mass_defect"]) < 1e-12
    return raw/lengths,filtered/lengths


def mix(applied,defect,weight,memory,depth):
    """Damped Anderson update using panel-speed residuals (Walker & Ni, 2011)."""
    trial = applied+weight*defect
    if not depth:
        return trial
    memory.append((defect,trial))
    if len(memory)>depth+1:
        memory.pop(0)
    if len(memory)==1:
        return trial
    # Minimize the norm of an affine combination of recent defects.
    # Apply the same coefficients to complete relaxed wall fields.
    differences = np.column_stack([r-defect for r,_ in memory[:-1]])
    coeff = np.linalg.lstsq(differences,-defect,rcond=1.e-10)[0]
    return trial+np.column_stack([x-trial for _,x in memory[:-1]])@coeff


def configure_grid(case,n,placement,padding):
    """Move the far field out by whole cells, preserving all interior face locations."""
    shift = [0,0] if placement=="centered" else [.37,-.23]
    domain = case["domain"]
    for axis in range(2):
        delta = padding*(domain["upper"][axis]-domain["lower"][axis])/n
        domain["lower"][axis] -= delta
        domain["upper"][axis] += delta
    size = n+2*padding
    case["grid"].update(cells=[size,size],translation_fraction=shift)
    return size


# Relaxation of the first updates after a starting fit gives way to the final one.
SWITCH_WEIGHT, SWITCH_STEPS = .25, 4


def remap(speeds,old,new):
    """Speeds on new panels with the same flow through each part of the contour. `old` and `new` are panel lengths."""
    old,new = (np.r_[0,np.cumsum(x)]/np.sum(x) for x in (old,new))
    through = np.r_[0,np.cumsum(speeds*np.diff(old))]
    return np.diff(np.interp(new,old,through))/np.diff(new)


def saved_speeds(folder,lengths,intervals,length):
    """Wall and wake speeds of a converged run of `chain`, moved to these panels and wake intervals."""
    history = json.loads((folder/"history.json").read_text(encoding="utf-8"))
    if history["status"]!="criteria_met":
        raise ValueError(f"{folder} did not converge")
    old = json.loads((folder/f"step-{len(history['history'])-1:02d}.json").read_text(encoding="utf-8"))
    wall = remap(np.array(old["wall_normal_speed"]),abs(np.diff(polygon(old))),lengths)
    if not intervals:
        return wall,np.zeros(0)
    wake = old["wake"].get("displacement")
    if wake is None or wake["length_over_c"]!=length:
        raise ValueError(f"The wake of {folder} does not have a length of {length:g} chords")
    speeds = np.array(wake["normal_speed"])
    return wall,remap(speeds,np.ones(len(speeds)),np.ones(intervals))


def chain(solve,verify,root,n,placement,width_cells,steps,transition_length=0.,depth=0,
          wake_intervals=0,wake_length=.5,wake_decay=.05,surface_transport=False,equilibrium=False,
          stride=1,padding=0,tolerance=1.e-4,wall_fit=None,replay_from=None,align_wake=False,
          alpha=None,trip=None,case=None,start_fit=None,start_steps=4,start_from=None):
    case = baseline() if case is None else json.loads(json.dumps(case))
    if alpha is not None:
        case["freestream"]["angle_of_attack_deg"] = alpha
    if trip is not None:
        case["boundary_layer"]["trip_s_over_c"] = trip
    if wall_fit is not None:
        case["solver"]["wall_velocity_fit"] = wall_fit
    case["boundary_layer"]["station_stride"] = stride
    case["boundary_layer"]["transition_length_over_c"] = transition_length
    if surface_transport:
        case["boundary_layer"]["turbulent_model"] = "energy_shear_lag"
    n = configure_grid(case,n,placement,padding)
    width = width_cells*(case["domain"]["upper"][0]-case["domain"]["lower"][0])/n
    vertices = polygon(case)
    lengths = abs(np.diff(vertices))
    applied = np.zeros_like(lengths)
    wake_applied = np.zeros(wake_intervals)
    height = np.zeros(wake_intervals)
    if start_from is not None:
        applied,wake_applied = saved_speeds(start_from,lengths,wake_intervals,wake_length)
    speed = case["freestream"]["speed"]
    rho = case["freestream"]["density"]
    out = root/f"{placement}-{n}-w{width_cells:g}"
    out.mkdir()
    history,memory = [],[]
    report = dict(grid=n,placement=placement,width_cells=width_cells,weight=.5,anderson_depth=depth,
                  station_stride=stride,padding_cells=padding,coupling_tolerance=tolerance,
                  transition_length_over_c=transition_length,status="iteration_limit",history=history)
    report["turbulent_model"] = case["boundary_layer"].get("turbulent_model","head")
    report["wall_velocity_fit"] = case["solver"]["wall_velocity_fit"]
    report["alpha_deg"] = case["freestream"]["angle_of_attack_deg"]
    for key in ("trip_s_over_c","trip_x_over_c"):
        if key in case["boundary_layer"]:
            report[key] = case["boundary_layer"][key]
    if wake_intervals:
        method = "energy_shear_lag" if wake_decay is None else "prescribed_shape_decay"
        cfg = case["wake"]["displacement"] = dict(length_over_c=wake_length,method=method)
        report.update(wake_intervals=wake_intervals,wake_length_over_c=wake_length,wake_method=method)
        if align_wake:
            report.update(path_tolerance=1.e-6,path_relaxation=.65)
        if wake_decay is not None:
            report["wake_decay_over_c"] = cfg["decay_length_over_c"] = wake_decay
        elif surface_transport:
            cfg["shear_initialization"] = "joined_equilibrium" if equilibrium else "surface_match"
            report["shear_initialization"] = cfg["shear_initialization"]
    final_fit = case["solver"]["wall_velocity_fit"]
    if start_fit:
        report.update(start_fit=start_fit,start_steps=start_steps,switch_weight=SWITCH_WEIGHT,switch_steps=SWITCH_STEPS)
    if start_from is not None:
        report["start_from"] = str(start_from)
    stable = raw_stable = 0
    # Rebuild Anderson memory and consecutive pass counts from the original
    # inputs and native outputs. The source campaign stays untouched.
    saved_steps = 0
    if replay_from is not None:
        saved = replay_from/out.name
        old = json.loads((saved/"history.json").read_text())
        saved_steps = len(old["history"])
        if old["status"] not in ("criteria_met","iteration_limit") or saved_steps>steps+1:
            raise ValueError(f"Expected a completed or step-limited prefix in {saved}")
    for i in range(steps+1):
        name = f"step-{i:02d}"
        if start_fit:
            # A smoother wall speed first: the uncoupled layer may separate on the final one.
            case["solver"]["wall_velocity_fit"] = start_fit if i<start_steps else final_fit
            if i==start_steps:
                memory.clear()
        if wake_intervals:
            cfg["normal_speed"] = wake_applied.tolist()
            if align_wake:
                cfg["y_over_c"] = height.tolist()
        try:
            flow,_ = run(solve,out,case,vertices,name,applied.tolist() if i or start_from is not None else None,
                         replay=saved if i<saved_steps else None)
        except subprocess.CalledProcessError:
            path = out/name/"result.json"
            failure = json.loads(path.read_text()).get("failure") if path.exists() else None
            if failure is None:
                raise
            status = "layer_failure" if failure["code"]=="boundary_layer" else "outer_failure"
            report.update(status=status,failed_step=i,failure=failure)
            break
        raw,target = wall_targets(verify,case,out/name,lengths,width)
        residual = (target-applied)/speed
        physical = (raw-applied)/speed
        assert abs(flow["wall"]+rho*float(lengths@applied)) < 1e-12
        layer = json.loads((out/name/"boundary_layer.json").read_text())
        ends = [layer[side]["end_s"]/case["reference"]["length"] for side in ("upper","lower")]
        distance = (layer["stagnation_contour_arc"]-lengths.cumsum()+lengths/2)/case["reference"]["length"]
        # Positive distance lies on the upper path, which may have its own trip.
        trip = np.where(distance>0,layer["upper"]["trip_s_over_c"],layer["lower"]["trip_s_over_c"])
        near = abs(abs(distance)-trip)<.015
        energy = lengths*physical**2
        peak = int(np.argmax(abs(physical)))
        row = dict(step=i,raw_peak=float(max(abs(physical))),peak=float(max(abs(residual))),
                   raw_rms=float(np.sqrt(np.average(physical**2,weights=lengths))),
                   rms=float(np.sqrt(np.average(residual**2,weights=lengths))),
                   raw_peak_panel=peak,raw_peak_signed_arc=float(distance[peak]),
                   near_trip_fraction=float(energy[near].sum()/energy.sum()) if energy.sum() else 0.,
                   lift=flow["lift"],drag=flow["drag_wake_momentum"],endpoints=ends,
                   mass_gap=rho*float(lengths@(target-applied)),outer=flow["outer_residual"])
        if wake_intervals:
            wake_file = json.loads((out/name/"viscous_wake.json").read_text())
            wake = wake_file["downstream"]
            assert wake["method"]==method
            if "shear_initialization" in report:
                assert wake["shear_initialization"]==report["shear_initialization"]
                row["inlet_shear"] = wake_file["inlet"]["shear_coefficient"]
                if not equilibrium:
                    sides = [layer[key] for key in ("upper","lower")]
                    root_shear = np.average([np.sqrt(p["shear_coefficient"]) for p in sides],
                                            weights=[p["momentum_thickness"] for p in sides])
                    assert abs(row["inlet_shear"]-root_shear**2)<1.e-13
            stations = wake["stations"]
            wake_target = np.array([p["target_normal_speed"] for p in stations])
            ds = wake["spacing"]
            assert len(stations)==wake_intervals
            exit_mass = stations[-1]["mass_defect"]
            assert abs(rho*(lengths@raw+ds*wake_target.sum())-exit_mass)<1.e-12
            row.update(wake_peak=float(max(abs(wake_target-wake_applied))/speed),
                       wake_exit_drag=stations[-1]["drag_extrapolated"],
                       wake_exit_mass=exit_mass,
                       combined_mass_gap=row["mass_gap"]+rho*ds*float((wake_target-wake_applied).sum()),
                       global_mass_imbalance=flow["global_mass_imbalance"])
            assert abs(row["combined_mass_gap"]-(exit_mass-flow["far"]))<=case["solver"]["mass_balance_tolerance"]
            if align_wake:
                stations = np.loadtxt(out/name/"wake_path.csv",delimiter=",",skiprows=1,ndmin=2)
                correction = stations[:,4]-height
                row.update(path_peak=float(max(abs(correction))),exit_y_over_c=float(height[-1]))
                height += report["path_relaxation"]*correction
        if i:
            row["delta_lift"] = abs(row["lift"]-history[-1]["lift"])
            row["endpoint_change"] = float(max(abs(np.array(ends)-history[-1]["endpoints"])))
            settled = (row["delta_lift"]<=1e-5 and row["endpoint_change"]<=1e-3
                       and row.get("wake_peak",0.)<=tolerance
                       and (not align_wake or row["path_peak"]<=report["path_tolerance"]))
            settled = settled and not (start_fit and i<=start_steps)
            stable = stable+1 if settled and row["peak"]<=tolerance else 0
            raw_stable = raw_stable+1 if settled and row["raw_peak"]<=tolerance else 0
        history.append(row)
        if stable>=3:
            report["status"] = "criteria_met" if raw_stable>=3 else "filtered_only"
            break
        # Right after the switch the wall speed at a sharp edge changes most, and full steps
        # can overshoot until the layer leaves the attached model (issue #49).
        weight = SWITCH_WEIGHT if start_fit and start_steps<=i<start_steps+SWITCH_STEPS else report["weight"]
        if wake_intervals:
            mixed = mix(np.r_[applied,wake_applied],np.r_[target-applied,wake_target-wake_applied],
                        weight,memory,depth)
            applied,wake_applied = mixed[:len(lengths)],mixed[len(lengths):]
        else:
            applied = mix(applied,target-applied,weight,memory,depth)
    report["message"] = describe(report)
    (out/"history.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    return report


def describe(report):
    """One line that says how a run ended and, if it failed, why and where."""
    history = report["history"]
    updates = len(history)-1
    if report["status"]=="criteria_met":
        return f"converged after {updates} updates"
    if report["status"] in ("layer_failure","outer_failure"):
        when = "in the one-way solve" if report["failed_step"]==0 else f"at update {report['failed_step']}"
        where = "boundary layer" if report["status"]=="layer_failure" else "outer solve"
        return f"stopped {when}, {where}: {report['failure']['message']}"
    last = history[-1]
    parts = [f"wall residual {last['raw_peak']:.1e}"]
    if "wake_peak" in last:
        parts.append(f"wake residual {last['wake_peak']:.1e}")
    if "delta_lift" in last:
        parts.append(f"lift change {last['delta_lift']:.1e}")
    limit = report["coupling_tolerance"]
    if report["status"]=="filtered_only":
        return f"only the filtered residual met {limit:.0e} after {updates} updates: "+", ".join(parts)
    return f"no convergence in {updates} updates (limit {limit:.0e}): "+", ".join(parts)


def plot(root,path):
    plt = plotting.pyplot()
    from matplotlib.ticker import MaxNLocator

    reports = [json.loads(p.read_text()) for p in root.glob("*/history.json")]
    tolerance, = {r.get("coupling_tolerance",1.e-4) for r in reports}
    widths = sorted({r["width_cells"] for r in reports})
    colors = dict(zip(widths,plt.get_cmap("viridis")(np.linspace(.12,.72,len(widths)))))
    fig,axes = plt.subplots(3,2,figsize=(10,8),sharex="col",sharey="row",layout="constrained")
    fig.suptitle("Fixed-trip wall feedback at 1° incidence",weight="bold")
    for col,placement in enumerate(("centered","shifted")):
        top,mid,bottom = axes[:,col]
        top.set_title(placement.capitalize()+" grid")
        for report in sorted(reports,key=lambda r:r["width_cells"]):
            if report["placement"]!=placement:
                continue
            width = report["width_cells"]
            h = report["history"]
            label = f"Filter width {width:g}h" if width else "Unfiltered"
            for ax,key in zip((top,mid,bottom),("peak","raw_peak","drag")):
                if ax is bottom and report["status"]=="layer_failure":
                    continue
                values = [r[key] for r in h]
                ax.plot([r["step"] for r in h],values,"o-",color=colors[width],
                        label=label,ms=4)
                if h and report["status"]=="layer_failure":
                    ax.scatter(h[-1]["step"],values[-1],marker="x",color=plotting.ALERT,s=55,zorder=4)
        for ax in (top,mid):
            ax.set_yscale("log")
            ax.axhline(tolerance,color=plotting.ORANGE,ls="--",lw=1.)
        for ax in (top,mid,bottom):
            ax.grid(axis="y",alpha=.2)
        bottom.ticklabel_format(axis="y",style="plain",useOffset=False)
        bottom.xaxis.set_major_locator(MaxNLocator(integer=True))
        bottom.set_xlabel("Feedback update")
    axes[0,0].set_ylabel("Peak mismatch against\napplied model / U∞")
    axes[1,0].set_ylabel("Peak mismatch against\nraw target / U∞")
    axes[2,0].set_ylabel("Estimated wake drag coefficient\n(completed runs)")
    axes[0,0].plot([],[],ls="--",color=plotting.ORANGE,label="Tolerance")
    axes[0,0].plot([],[],ls="none",marker="x",color=plotting.ALERT,label="Last state before failure")
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc="outside lower center",
               ncol=len(widths)+2,fontsize=9,frameon=False)
    plotting.save(fig,path)


if __name__=="__main__":
    if sys.argv[1:2]==["--plot-saved"]:
        plot(Path(sys.argv[2]),Path(sys.argv[3]))
        raise SystemExit
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solve","verify","out"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("--grid",type=int,default=320)
    parser.add_argument("--alpha",type=float,help="incidence in degrees; the case file's 1° when omitted")
    parser.add_argument("--trip",type=float,help="trip distance from stagnation / chord; the case file's 0.1 when omitted")
    parser.add_argument("--trip-x",type=float,help="trip position in x / chord on both sides, instead of --trip")
    parser.add_argument("--case",type=Path,help="case file, such as one written by `aero airfoil`; the Joukowski airfoil when omitted")
    parser.add_argument("--wall-fit",choices=("tapered_shared_nose","cubic_nose","constrained_cubic_nose","focal_nose","focal_edges"))
    parser.add_argument("--start-fit",choices=("tapered_shared_nose","focal_nose"),
                        help="wall fit of the first updates, where the uncoupled layer fails with the final one")
    parser.add_argument("--start-steps",type=int,default=4,help="number of solves with --start-fit")
    parser.add_argument("--start-from",type=Path,
                        help="output folder of a converged run whose wall and wake speeds start this one")
    parser.add_argument("--station-stride",type=int,default=1,help="sample every Nth boundary-layer station")
    parser.add_argument("--padding-cells",type=int,default=0,help="add cells on each side at fixed spacing")
    parser.add_argument("--coupling-tolerance",type=float,default=1.e-4,
                        help="peak body and wake speed residuals / freestream, at most 1e-4")
    parser.add_argument("--anderson-depth",type=int,default=0,help="number of previous wall fields to mix")
    parser.add_argument("--transition-length",type=float,default=0.,help="25–75%% intermittency distance / chord")
    parser.add_argument("--steps",type=int,default=15)
    parser.add_argument("--replay-from",type=Path,help="recheck a saved prefix before extending in a new directory")
    parser.add_argument("--wake-intervals",type=int,default=0,help="zero disables downstream feedback")
    parser.add_argument("--wake-length",type=float,default=.5,help="wake extent / chord")
    parser.add_argument("--align-wake",action="store_true",help="iterate the viscous wake along the local mean flow")
    parser.add_argument("--surface-transport",action="store_true",help="transport energy and shear on both surfaces")
    parser.add_argument("--equilibrium-inlet",action="store_true",help="reset transported surface shear at the wake inlet")
    model = parser.add_mutually_exclusive_group()
    model.add_argument("--wake-decay",type=float,default=.05,help="shape decay scale / chord")
    model.add_argument("--wake-transport",action="store_const",dest="wake_decay",const=None,
                       help="transport turbulent wake energy and shear")
    parser.add_argument("--require-convergence",action="store_true",
                        help="return failure unless every run meets the raw stopping criteria")
    parser.add_argument("--widths",type=float,nargs="+",default=[0.,1.,.5])
    parser.add_argument("--plot",type=Path)
    args = parser.parse_args()
    if args.grid<16 or args.padding_cells<0 or args.station_stride<1:
        parser.error("expected at least 16 cells, nonnegative padding and a positive station stride")
    if not 0<args.coupling_tolerance<=1.e-4:
        parser.error("coupling tolerance must be positive and at most 1e-4")
    if args.equilibrium_inlet and not (args.surface_transport and args.wake_decay is None):
        parser.error("--equilibrium-inlet requires --surface-transport and --wake-transport")
    if args.align_wake and not args.wake_intervals:
        parser.error("--align-wake requires --wake-intervals")
    if args.wake_decay is None and not args.wake_intervals:
        parser.error("--wake-transport requires --wake-intervals")
    if args.wake_intervals<0 or any(x is not None and (not np.isfinite(x) or x<=0)
                                    for x in (args.wake_length,args.wake_decay)):
        parser.error("expected nonnegative wake intervals and positive lengths")
    if args.trip is not None and not 0<args.trip<1:
        parser.error("expected a trip between 0 and 1 chord")
    if args.trip_x is not None and (args.trip is not None or not 0<args.trip_x<1):
        parser.error("expected --trip-x between 0 and 1, without --trip")
    if args.start_steps<1:
        parser.error("expected at least one starting solve")
    case = json.loads(args.case.read_text(encoding="utf-8")) if args.case else baseline()
    case.setdefault("boundary_layer",dict(method="one_way_fixed_trip",trip_s_over_c=.1))
    case["solver"].setdefault("wall_velocity_fit","focal_nose")
    if case["boundary_layer"].get("method")!="one_way_fixed_trip":
        parser.error("coupled runs need the method one_way_fixed_trip in the case file")
    if args.trip is not None or args.trip_x is not None:
        for key in ("trip_s_over_c","trip_x_over_c"):
            case["boundary_layer"].pop(key,None)
        key,value = ("trip_s_over_c",args.trip) if args.trip is not None else ("trip_x_over_c",args.trip_x)
        case["boundary_layer"][key] = value
    if args.anderson_depth<0:
        parser.error("expected a nonnegative Anderson depth")
    if args.steps<1 or any(not np.isfinite(w) or w<0 for w in [*args.widths,args.transition_length]):
        parser.error("expected positive step count and finite nonnegative widths")
    starts = {}
    if args.start_from:
        for p in ("centered","shifted"):
            for w in args.widths:
                found = list(args.start_from.glob(f"{p}-*-w{w:g}/history.json"))
                if len(found)!=1:
                    parser.error(f"expected one {p} run of filter width {w:g} in {args.start_from}")
                starts[p,w] = found[0].parent
    args.out.mkdir(parents=True)
    failures = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(chain,args.solve.resolve(),args.verify.resolve(),args.out,
                            args.grid,p,w,args.steps,args.transition_length,args.anderson_depth,
                            args.wake_intervals,args.wake_length,args.wake_decay,args.surface_transport,args.equilibrium_inlet,
                            args.station_stride,args.padding_cells,args.coupling_tolerance,args.wall_fit,args.replay_from,
                            args.align_wake,args.alpha,None,case,args.start_fit,args.start_steps,starts.get((p,w)))
                for w in args.widths for p in ("centered","shifted")]
        for job in jobs:
            result = job.result()
            print(result["placement"],result["width_cells"],result["message"],flush=True)
            if result["status"]!="criteria_met":
                failures.append(result["placement"])
    if args.plot:
        plot(args.out,args.plot)
    if args.require_convergence and failures:
        raise SystemExit("Raw convergence checks failed on "+", ".join(failures))
