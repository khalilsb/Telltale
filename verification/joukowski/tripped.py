"""Compare fixed-trip Joukowski layers on mapped and numerical edge velocities."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import baseline
from aeroflow.checks import check
from wake_check import check_wakes, plot_wakes

SIDES = ("upper","lower")
TRIP = baseline()["boundary_layer"]["trip_s_over_c"]


def mapped_layer(verify,case,side,n,stride=None):
    """Evaluate the mapped velocity on a dense branch or the numerical panel layout."""
    flow,geom = case["freestream"],case["geometry"]
    c = case["reference"]["length"]
    a = np.radians(flow["angle_of_attack_deg"])
    offset = geom["circle_offset"]
    def circle(angle):
        return (1+offset)*np.exp(1j*angle)-offset

    def arc(angle):
        zeta = circle(angle)
        return np.r_[0.,np.cumsum(abs(np.diff(geom["map_scale"]*(zeta+1/zeta))))]

    def signed(angle):
        return -2*(np.sin(angle-a)+np.sin(a))/abs(1-1/circle(angle)**2)

    if stride is None:
        angle = np.linspace(np.pi+2*a,0 if side=="upper" else 2*np.pi,n+1)
        s = arc(angle)
        u = np.r_[0.,abs(signed(angle[1:-1])),np.cos(a)/(1+offset)]
    else:
        vertices = np.linspace(0.,2*np.pi,n+1)
        edges = arc(vertices)
        indices = np.arange(n)
        keep = np.minimum(indices,n-1-indices)%stride==0
        centers = ((edges[1:]+edges[:-1])/2)[keep]
        values = signed(((vertices[1:]+vertices[:-1])/2)[keep])
        cut = np.flatnonzero(values>=0)[0]
        stag = np.interp(0.,values[cut-1:cut+1],centers[cut-1:cut+1])
        if side=="upper":
            s,u,end = np.r_[0.,stag-centers[:cut][::-1]],np.r_[0.,-values[:cut][::-1]],stag
        else:
            s,u,end = np.r_[0.,centers[cut:]-stag],np.r_[0.,values[cut:]],edges[-1]-stag
        # The trailing edge continues the last two stations in a straight line, as in airfoil_trip_edges.
        line = u[-1]+(u[-1]-u[-2])*(end-s[-1])/(s[-1]-s[-2])
        s,u = np.r_[s,end],np.r_[u,line if line>0 else u[-1]]
    data = dict(stations=s.tolist(),speed=(flow["speed"]*u).tolist(),trip=TRIP*c,
                density=flow["density"],kinematic_viscosity=flow["dynamic_viscosity"]/flow["density"])
    proc = subprocess.run([verify,"--fixed-trip"],input=json.dumps(data),capture_output=True,text=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    rows = json.loads(proc.stdout)["states"]
    return np.array([[r["s"]/c,r["speed"],r["theta"]/c,r["delta_star"]/c] for r in rows])


def run(solve,root,n,placement,stride,reuse):
    case = baseline()
    c = case["reference"]["length"]
    name = f"{placement}-{n}-stride-{stride}"
    shift = [0.,0.] if placement=="centered" else [.37,-.23]
    case.update(case_id=name,grid=dict(cells=[n,n],translation_fraction=shift))
    case["boundary_layer"]["station_stride"] = stride
    dest = root/name
    cfg = dest.with_suffix(".json")
    if reuse:
        if json.loads(cfg.read_text())!=case:
            raise ValueError(f"retained case differs from requested inputs: {name}")
    else:
        cfg.write_text(json.dumps(case,indent=2))
        subprocess.run([solve,"--case",cfg,"--out",dest],check=True)
    result = json.loads((dest/"result.json").read_text())
    assert result["status"]=="converged" and "one_way_fixed_trip_diagnostic" in result["validity_flags"]
    meta = json.loads((dest/"boundary_layer.json").read_text())
    assert meta["station_stride"]==stride and meta["trip_s_over_c"]==TRIP
    with (dest/"boundary_layer.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    layers = {}
    for side in SIDES:
        branch = [r for r in rows if r["branch"]==side]
        end = meta[side]
        assert end["termination"]=="trailing_edge" and end["stations"]==len(branch)
        assert sum(float(r["s"])==TRIP*c for r in branch)==1
        assert all((r["regime"]=="turbulent")==(float(r["s"])>=TRIP*c) for r in branch)
        assert not branch[0]["cf"] and all(float(r["cf"])>0 for r in branch[1:])
        curve = np.array([[float(r["s"])/c,float(r["edge_speed"]),
                           float(r["momentum_thickness"])/c,float(r["displacement_thickness"])/c]
                          for r in branch])
        assert np.all(np.isfinite(curve)) and np.all(np.diff(curve[:,0])>0)
        assert curve[0,1]==0 and np.all(curve[:,2:]>0)
        _,speed,theta,delta = curve[-1]
        np.testing.assert_allclose([end["mass_defect"],end["momentum_defect"]],
            case["freestream"]["density"]*c*np.array([speed*delta,speed**2*theta]),rtol=1e-12)
        layers[side] = curve
    geom = case["geometry"]
    angles = np.linspace(0.,2*np.pi,geom["panels"]+1)
    z = (1+geom["circle_offset"])*np.exp(1j*angles)-geom["circle_offset"]
    perimeter = geom["map_scale"]*sum(abs(np.diff(z+1/z)))
    assert abs(float(rows[0]["contour_arc"])-meta["stagnation_contour_arc"])<1e-12
    assert abs(meta["upper"]["end_s"]-meta["stagnation_contour_arc"])<1e-12
    assert abs(float(rows[-1]["contour_arc"])-perimeter)<1e-12
    # Only the inviscid loads must be independent of BL station spacing.
    return layers,{k:result["coefficients"][k] for k in ("lift","drag_pressure","moment")}


def campaign(solve,verify,root,quick,reuse):
    ref = {side:mapped_layer(verify,baseline(),side,4096) for side in SIDES}
    for side in SIDES:
        coarse = mapped_layer(verify,baseline(),side,2048)
        np.testing.assert_allclose(coarse[-1],ref[side][-1],rtol=1e-5,atol=0)
    grids = (160,) if quick else (160,320,640)
    strides = (1,4) if quick else (1,2,4)
    sampled = {(side,k):mapped_layer(verify,baseline(),side,baseline()["geometry"]["panels"],k)
               for side in SIDES for k in strides}
    jobs = [(n,p,k) for n in grids for p in ("centered","shifted") for k in strides]
    with ThreadPoolExecutor(max_workers=2) as pool:
        pending = {key:pool.submit(run,solve,root,*key,reuse) for key in jobs}
        solutions = {key:job.result() for key,job in pending.items()}
    records = []
    for (n,p,k),(curves,loads) in solutions.items():
        full,base_loads = solutions[n,p,1]
        assert loads==base_loads
        for side in SIDES:
            end,exact = curves[side][-1],ref[side][-1]
            error = end/exact-1
            change = end/full[side][-1]-1
            sampling = sampled[side,k][-1]/exact-1
            assert max(abs(sampling[2:]))<.001
            if k==1:
                tag = f"{n}² {p}, {side}"
                check(f"{tag}: trailing-edge arc, relative", error[0], below=.003)
                check(f"{tag}: trailing-edge theta, relative", error[2], below=.08)
            assert abs(error[0])<.003 and abs(error[2])<.08
            assert max(abs(change[2:]))<.001
            records.append(dict(grid=n,placement=p,stride=k,side=side,end_s_over_c=end[0],
                speed=end[1],theta_over_c=end[2],delta_over_c=end[3],theta_error=error[2],
                sampled_theta_error=sampling[2],sampled_delta_error=sampling[3],
                delta_error=error[3],speed_error=error[1],theta_stride_change=change[2],
                delta_stride_change=change[3]))
    for side in SIDES:
        for placement in ("centered","shifted"):
            subset = [r for r in records if r["placement"]==placement and r["stride"]==1 and r["side"]==side]
            for key in ("theta_error","delta_error","speed_error"):
                assert np.all(np.diff([abs(r[key]) for r in subset])<0)
    out = dict(analytic={side:ref[side][-1].tolist() for side in SIDES},runs=records)
    (root/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False))
    wakes = check_wakes(verify,root,ref,solutions,reuse)
    return ref,solutions,grids,wakes


def plot(path,ref,solutions,grids):
    plt = plotting.pyplot()

    fig,axes = plt.subplots(3,2,figsize=(10,8.6),sharey="row",layout="constrained")
    fig.suptitle("Fixed trip on a Joukowski airfoil at 1° incidence, Re = 4 million",weight="bold")
    colors = [plotting.ORANGE,plotting.BLUE,plotting.TEAL]
    for col,side in enumerate(SIDES):
        velocities,thickness,errors = axes[:,col]
        velocities.set_title(side.capitalize()+" surface")
        for n,color in zip(grids,colors):
            curve=solutions[n,"centered",1][0][side]
            velocities.plot(curve[:,0],curve[:,1],color=color,label=f"{n} × {n}")
            thickness.plot(curve[:,0],1000*curve[:,2],color=color)
        for ax,j,scale in ((velocities,1,1.),(thickness,2,1000.)):
            ax.plot(ref[side][:,0],scale*ref[side][:,j],"--",color="#223246",lw=1.4,label="Analytic edge speed")
            ax.axvline(TRIP,color=".5",ls=":",lw=1)
            ax.set_xlim(0,1.04)
        thickness.set_xlabel("Arc distance from stagnation, s/c")
        for offset,p,color in ((-.17,"centered","#3c659b"),(.17,"shifted",plotting.TEAL)):
            values=[100*(solutions[n,p,1][0][side][-1,2]/ref[side][-1,2]-1) for n in grids]
            bars=errors.bar(np.arange(len(grids))+offset,values,width=.32,color=color,label=p.capitalize())
            errors.bar_label(bars,fmt="%.2f",padding=2,fontsize=9)
        errors.set_xticks(range(len(grids)),grids)
        errors.set_xlabel("Cells per axis")
        errors.margins(y=.18)
        for ax in axes[:,col]:
            ax.grid(axis="y",alpha=.18)
    axes[0,0].set_ylabel("Edge speed / U∞")
    axes[1,0].set_ylabel("Momentum thickness, 1,000 θ/c")
    axes[2,0].set_ylabel("Trailing-edge θ error (%)")
    axes[0,0].legend(frameon=False,fontsize=8,ncol=2,loc="lower center")
    fig.legend(*axes[2,0].get_legend_handles_labels(),loc="outside lower center",ncol=2,frameon=False)
    plotting.save(fig,path)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solve",type=Path)
    parser.add_argument("verify",type=Path)
    parser.add_argument("--out",type=Path)
    parser.add_argument("--plot",type=Path)
    parser.add_argument("--wake-plot",type=Path)
    parser.add_argument("--quick",action="store_true")
    parser.add_argument("--reuse",action="store_true",help="Recheck matching saved flow cases under --out")
    args=parser.parse_args()
    if args.reuse and not args.out:
        parser.error("--reuse requires --out")
    with TemporaryDirectory() as tmp:
        root=args.out or Path(tmp)
        if args.out and not args.reuse:
            root.mkdir(parents=True)
        result=campaign(args.solve.resolve(),args.verify.resolve(),root,args.quick,args.reuse)
        if args.plot:
            plot(args.plot,*result[:3])
        if args.wake_plot:
            plot_wakes(result[3],args.wake_plot)
