"""Independent momentum, speed and transfer checks for a straight viscous wake."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.airfoil import baseline, polygon, run
from aeroflow.checks import check
from transition_feedback import check_convergence


def surface_inlet(directory,case,report):
    """Rebuild inlet shear from the two terminal surface CSV rows."""
    model = case["boundary_layer"].get("turbulent_model","head")
    config = case["wake"]["displacement"]
    default = "surface_match" if model=="energy_shear_lag" else "joined_equilibrium"
    method = config.get("shear_initialization",default)
    assert method==report["downstream"]["shear_initialization"]
    if model=="head":
        assert method=="joined_equilibrium"
        return None
    summary = json.loads((directory/"boundary_layer.json").read_text())
    assert summary["turbulent_model"]==model
    with (directory/"boundary_layer.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    total = weighted = 0.
    for side in ("upper","lower"):
        branch = [p for p in rows if p["branch"]==side]
        trip = case["reference"]["length"]*summary["trip_s_over_c"]
        for p in branch:
            if float(p["s"])<trip:
                assert not p["shear_coefficient"] and not p["energy_shape"]
            else:
                assert float(p["shear_coefficient"])>0 and 1.5<float(p["energy_shape"])<2.
        te = branch[-1]
        ct,theta = float(te["shear_coefficient"]),float(te["momentum_thickness"])
        assert ct==summary[side]["shear_coefficient"] and te["regime"]=="turbulent"
        total += theta
        weighted += theta*np.sqrt(ct)
    if method=="surface_match":
        shear = (weighted/total)**2
        np.testing.assert_allclose(report["inlet"]["shear_coefficient"],shear,rtol=1.e-13)
        return shear
    return None


def check_path(case,report,unforced=False,directory=None):
    data = report["downstream"]
    stations = data["stations"]
    rows = [report["inlet"],*stations]
    def column(key):
        return np.array([p[key] for p in rows])
    rho,speed,area = (report[k] for k in ("density","freestream_speed","reference_area"))
    geometry = case["geometry"]
    cfg = case["wake"]["displacement"]
    chord = case["reference"]["length"]
    n = len(cfg["normal_speed"])
    s = np.linspace(0.,chord*cfg["length_over_c"],n+1)
    np.testing.assert_allclose([p["s"] for p in stations],s[1:],rtol=1.e-13)
    u,h = column("edge_speed"),column("shape_factor")
    theta,delta = column("momentum_thickness"),column("displacement_thickness")
    mass,momentum = column("mass_defect"),column("momentum_defect")
    assert data["method"]==cfg.get("method","prescribed_shape_decay")
    if data["method"]=="energy_shear_lag":
        from wake_transport import compare
        assert data["kinematic_viscosity"]==case["freestream"]["dynamic_viscosity"]/rho
        compare(report,surface_inlet(directory,case,report))
    else:
        np.testing.assert_allclose(h,1+(h[0]-1)/np.sqrt(1+s/(chord*cfg["decay_length_over_c"])),rtol=1.e-13)
        # The prescribed model uses a single trapezoidal H per interval.
        balance = np.diff(np.log(momentum))+.5*(h[1:]+h[:-1])*np.diff(np.log(u))
        assert max(abs(balance))<1.e-13
    np.testing.assert_allclose(delta,h*theta,rtol=1.e-13)
    np.testing.assert_allclose(mass,rho*u*delta,rtol=1.e-13)
    np.testing.assert_allclose(momentum,rho*u**2*theta,rtol=1.e-13)
    target = np.array([p["target_normal_speed"] for p in stations])
    np.testing.assert_allclose(rho*np.diff(s)*target,np.diff(mass),rtol=0,atol=1.e-14)
    drag = np.r_[report["drag_wake_momentum"],[p["drag_extrapolated"] for p in stations]]
    np.testing.assert_allclose(drag,2*theta/area*(u/speed)**((h+5)/2),rtol=1.e-13)
    if unforced:
        q = 1+s[1:]/(2*geometry["map_scale"])
        zeta = q+np.sqrt(q*q-1)
        offset = geometry["circle_offset"]
        alpha = np.radians(case["freestream"]["angle_of_attack_deg"])
        exact = np.cos(alpha)*(1-((1+offset)/(zeta+offset))**2)/(1-zeta**-2)
        return float(max(abs(u[1:]/speed-exact)))


def check_alignment(case,step,report):
    """Independently reconstruct the path, arc budget and source first moment."""
    cfg = case["wake"]["displacement"]
    c = case["reference"]["length"]
    n = len(cfg["normal_speed"])
    ds = cfg["length_over_c"]/n
    x,y,u,v,target = np.loadtxt(step/"wake_path.csv",delimiter=",",skiprows=1,ndmin=2).T
    np.testing.assert_allclose(y,cfg["y_over_c"],rtol=0,atol=1.e-14)
    dx,dy = np.diff(np.r_[0.,x]),np.diff(np.r_[0.,y])
    assert min(dx)>0 and min(u)>0
    np.testing.assert_allclose(np.hypot(dx,dy),ds,atol=1.e-14,rtol=0)
    direction = dx+1j*dy
    direction[:-1] += direction[1:]
    ut = (u*direction.real+v*direction.imag)/abs(direction)
    stations = report["downstream"]["stations"]
    np.testing.assert_allclose(ut,[p["edge_speed"] for p in stations],atol=1.e-13,rtol=0)
    sine = np.r_[0.,v/np.hypot(u,v)]
    np.testing.assert_allclose(target,np.cumsum(.5*ds*(sine[:-1]+sine[1:])),atol=1.e-14,rtol=0)
    idx,col,j,height,w,length,flux = np.loadtxt(step/"wake_deposits.csv",delimiter=",",skiprows=1,ndmin=2).T
    idx,col,j = idx.astype(int),col.astype(int),j.astype(int)
    assert min(idx)>=0 and max(idx)<n and min(w)>=0 and max(w)<=1 and min(length)>0
    diag = json.loads((step/"diagnostics.json").read_text())
    box = case["domain"]
    xf,yf = [np.linspace(lo-center,hi-center,count+1) for lo,hi,center,count in
             zip(box["lower"],box["upper"],diag["center"],case["grid"]["cells"])]
    if np.min(abs(yf))>1.e-9*(yf[1]-yf[0]):
        yf = np.sort(np.r_[yf,0.])
    yc = .5*(yf[:-1]+yf[1:])/c
    assert min(j)>=1 and max(j)<len(yc)
    np.testing.assert_allclose((1-w)*yc[j-1]+w*yc[j],height,atol=1.e-13,rtol=0)
    np.testing.assert_allclose(np.bincount(idx,length),ds*c,atol=1.e-13,rtol=0)
    np.testing.assert_allclose(np.bincount(idx,height*length),ds*c*(y-.5*dy),atol=1.e-13,rtol=0)
    # Check every column's share of each source, including partially crossed cells.
    faces = (xf-2*case["geometry"]["map_scale"])/c
    span = np.maximum(0.,np.minimum(x[:,None],faces[1:])-np.maximum((x-dx)[:,None],faces[:-1]))
    actual = np.zeros_like(span)
    np.add.at(actual,(idx,col),length)
    np.testing.assert_allclose(actual,span*(ds*c/dx[:,None]),atol=1.e-13,rtol=0)
    expected = -case["freestream"]["density"]*np.array(cfg["normal_speed"])[idx]*length
    np.testing.assert_allclose(flux,expected,rtol=1.e-13,atol=1.e-15)
    assert abs(flux.sum()-diag["viscous_wake_mass_flux"])<1.e-12
    return target-y


def check_solver(exe,root):
    case = baseline()
    # The flat-path equivalence check resolves differences below 1e-10.
    case["solver"].update(nonlinear_tolerance=1.e-11,mass_balance_tolerance=5.e-11)
    case["boundary_layer"]["transition_length_over_c"] = .01
    vertices = polygon(case)
    velocities = [-.015]*4+[.002]*12
    wake = case["wake"]["displacement"] = dict(length_over_c=.5,decay_length_over_c=.05)
    changes = []
    for label,shift in (("centered",[0,0]),("shifted",[.37,-.23])):
        case["grid"].update(cells=[160,160],translation_fraction=shift)
        runs = {}
        for tag,angle,values in (("free",0,[0.]*16),("source",0,velocities),("rotated",23,velocities)):
            wake["normal_speed"] = values
            case["wake"]["angle_deg"] = angle
            name = label+"-"+tag
            flow,_ = run(exe,root,case,vertices,name,None)
            report = json.loads((root/name/"viscous_wake.json").read_text())
            err = check_path(case,report,tag=="free")
            if tag=="free":
                print(label,"maximum unforced speed error",err)
                check(f"{label}: unforced wake speed error / U", err, below=.001)
            runs[tag] = flow["lift"],np.array([p["edge_speed"] for p in report["downstream"]["stations"]])
        changes.append(runs["source"][0]-runs["free"][0])
        assert max(abs(runs["source"][1]-runs["free"][1]))>.001
        for src,rot in zip(runs["source"],runs["rotated"]):
            np.testing.assert_allclose(src,rot,atol=2.e-7,rtol=0)
        for tag,height in (("flat",np.zeros(16)),("bent",.018*np.sin(np.arange(1,17)*np.pi/8))):
            wake["y_over_c"] = height.tolist()
            name = label+"-"+tag
            flow,_ = run(exe,root,case,vertices,name,None)
            report = json.loads((root/name/"viscous_wake.json").read_text())
            check_alignment(case,root/name,report)
            speeds = [p["edge_speed"] for p in report["downstream"]["stations"]]
            if tag=="flat":
                np.testing.assert_allclose(speeds,runs["rotated"][1],atol=1.e-10,rtol=0)
                assert abs(flow["lift"]-runs["rotated"][0])<1.e-10
            else:
                assert np.max(abs(speeds-runs["rotated"][1]))>1.e-5
        del wake["y_over_c"]
    for heights,reason in (([0.],"one wake y_over_c"),([.04]*16,"interval height")):
        wake["y_over_c"] = heights
        cfg = root/"invalid-path.json"
        cfg.write_text(json.dumps(case))
        proc = subprocess.run([exe,"--case",cfg,"--out",root/"invalid-path"],capture_output=True,text=True)
        assert proc.returncode==2 and reason in proc.stderr,proc.stderr
    del wake["y_over_c"]
    print("Lift response to identical forcing",changes)
    check("Lift response to wake forcing, grid placement spread", changes[1]-changes[0], below=.001)
    case["wake"]["displacement"] = dict(length_over_c=.5,method="energy_shear_lag",normal_speed=velocities)
    run(exe,root,case,vertices,"transport",None)
    check_path(case,json.loads((root/"transport"/"viscous_wake.json").read_text()))
    case["boundary_layer"]["turbulent_model"] = "energy_shear_lag"
    run(exe,root,case,vertices,"matched",None)
    check_path(case,json.loads((root/"matched"/"viscous_wake.json").read_text()),directory=root/"matched")
    del case["boundary_layer"]["turbulent_model"]
    case["wake"]["displacement"] = wake
    for length,reason in ((.02,"wake spacing"),(1.,"sampling grid")):
        wake["length_over_c"] = length
        cfg = root/"invalid.json"
        cfg.write_text(json.dumps(case))
        proc = subprocess.run([exe,"--case",cfg,"--out",root/"invalid"],capture_output=True,text=True)
        assert proc.returncode==2 and reason in proc.stderr,proc.stderr


def check_wall(case,step,row):
    """Integrate by panel endpoints independently of the Cartesian subface transfer."""
    layer = json.loads((step/"boundary_layer.json").read_text())
    with (step/"boundary_layer.csv").open(newline="") as stream:
        points = list(csv.DictReader(stream))
    lengths = abs(np.diff(polygon(case)))
    arc = np.r_[0.,lengths.cumsum()]-layer["stagnation_contour_arc"]
    defect = np.zeros_like(arc)
    for i,(side,sign) in enumerate((("upper",-1),("lower",1))):
        branch = [p for p in points if p["branch"]==side]
        s = [float(p["s"]) for p in branch]
        flux = [float(p["edge_speed"])*float(p["displacement_thickness"]) for p in branch]
        assert s[-1]/case["reference"]["length"]==row["endpoints"][i]
        defect += sign*np.interp(sign*arc,s,flux,left=0.)
    delta = np.diff(defect)/lengths-case.get("wall_normal_speed",0.)
    flow = case["freestream"]
    assert abs(max(abs(delta))/flow["speed"]-row["raw_peak"])<1.e-10,step
    assert abs(flow["density"]*(lengths@delta)-row["mass_gap"])<1.e-12,step


def audit(root):
    """Replay native outputs and recompute the stopping tests on both placements."""
    pairs = []
    for placement in ("centered","shifted"):
        path, = root.glob(f"{placement}-*-w0/history.json")
        data = json.loads(path.read_text())
        assert data["status"]=="criteria_met",path
        assert data["width_cells"]==0 and data["placement"]==placement
        history = data["history"]
        check_convergence(data)
        for i,row in enumerate(history):
            assert row["step"]==i
            step = path.parent/f'step-{row["step"]:02d}'
            case = json.loads(step.with_suffix(".json").read_text())
            cfg = case["wake"]["displacement"]
            aligned = "y_over_c" in cfg
            assert aligned==("path_tolerance" in data)
            if aligned:
                if i==0:
                    expected_height = np.zeros(len(cfg["normal_speed"]))
                np.testing.assert_allclose(cfg["y_over_c"],expected_height,rtol=0,atol=1.e-13)
            if i==0:
                data["initial_case"] = case
            else:
                fixed = dict(case,case_id="step-00")
                fixed.pop("wall_normal_speed")
                cfg = case["wake"]["displacement"]
                fixed["wake"] = dict(case["wake"],displacement=dict(cfg,normal_speed=[0.]*len(cfg["normal_speed"])))
                if aligned:
                    fixed["wake"]["displacement"]["y_over_c"] = [0.]*len(cfg["y_over_c"])
                assert fixed==data["initial_case"],step
            report = json.loads((step/"viscous_wake.json").read_text())
            if aligned:
                correction = check_alignment(case,step,report)
                assert abs(max(abs(correction))-row["path_peak"])<1.e-13
                expected_height = np.array(cfg["y_over_c"])+data["path_relaxation"]*correction
            result = json.loads((step/"result.json").read_text())
            diag = json.loads((step/"diagnostics.json").read_text())
            assert result["status"]=="converged"
            assert result["coefficients"]["lift"]==row["lift"]
            assert report["drag_wake_momentum"]==row["drag"]
            check_wall(case,step,row)
            error = check_path(case,report,row["step"]==0,step)
            if error is not None:
                data["initial_speed_error"] = error
                assert error<.001
            stations = report["downstream"]["stations"]
            targets = np.array([p["target_normal_speed"] for p in stations])
            imposed = case["wake"]["displacement"]["normal_speed"]
            gap = max(abs(targets-imposed))/case["freestream"]["speed"]
            assert abs(row["wake_peak"]-gap)<1.e-13
            total = diag["wall_mass_flux"]+diag["viscous_wake_mass_flux"]
            assert abs(total+diag["farfield_mass_flux"])<=case["solver"]["mass_balance_tolerance"]
            assert abs(stations[-1]["mass_defect"]+total-row["combined_mass_gap"])<1.e-12
        assert stations[-1]["drag_extrapolated"]==row["wake_exit_drag"]
        data["pressure_drag"] = result["coefficients"]["drag_pressure"]
        data["wake_method"] = report["downstream"]["method"]
        data["profile"] = dict(s=[0.,*[p["s"]/case["reference"]["length"] for p in stations]],
                               shape=[p["shape_factor"] for p in [report["inlet"],*stations]],
                               drag=[row["drag"],*[p["drag_extrapolated"] for p in stations]],
                               mass=[report["inlet"]["mass_defect"],*[p["mass_defect"] for p in stations]])
        print(root.name,placement,row["step"],*(f"{row[k]:.8g}" for k in
              ("raw_peak","wake_peak","lift","drag","wake_exit_drag","combined_mass_gap")),
              f'speed error {data["initial_speed_error"]:.3g}')
        pairs.append(data)
    return pairs


def plot(pairs,path):
    plt = plotting.pyplot()
    from matplotlib.ticker import MaxNLocator

    fig,axes = plt.subplots(2,2,figsize=(10,7.2),layout="constrained")
    fig.suptitle("Coupled airfoil and wake   •   Joukowski at 1°",weight="bold")
    top,bottom = axes
    for ax,data in zip(top,pairs[0]):
        history = data["history"]
        for key,label,color in (("raw_peak","Body",plotting.BLUE),("wake_peak","Wake",plotting.ORANGE)):
            ax.semilogy([r["step"] for r in history],[r[key] for r in history],
                        "o-",ms=4,label=label,color=color)
        ax.axhline(data.get("coupling_tolerance",1.e-4),ls="--",color=".35",lw=1)
        ax.set(title=f'{data["placement"].capitalize()} grid, {data["grid"]}², {data["wake_intervals"]} intervals',
               xlabel="Feedback update",ylabel="Peak speed residual / U∞")
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.legend(frameon=False)
    colors = (plotting.BLUE,plotting.ORANGE,plotting.TEAL,plotting.PURPLE,plotting.GOLD)
    methods = {pair[0]["wake_method"] for pair in pairs}
    compare_models = len(methods)>1
    same_grid = len({(p[0]["grid"],p[0]["wake_intervals"],p[0]["wake_length_over_c"]) for p in pairs})==1
    for k,pair in enumerate(pairs):
        for style,data in zip(("-","--"),pair):
            model = ("Transport" if data["wake_method"]=="energy_shear_lag"
                     else f'Decay {data["wake_decay_over_c"]:g}c')
            label = f'{data["grid"]}², {data["wake_intervals"]} intervals, {data["wake_length_over_c"]:g}c'
            if compare_models:
                label = model if same_grid else f"{model}, {label}"
            if style=="--":
                label = None
            profile = data["profile"]
            for ax,key,scale in zip(bottom,("shape" if compare_models else "mass","drag"),(1.,1.e4)):
                ax.plot(profile["s"],np.array(profile[key])*scale,ls=style,lw=1.8,
                        color=colors[k%len(colors)],label=label)
    if compare_models:
        bottom[0].set(title="Wake shape vs. prescribed decay",ylabel="Shape factor H = δ* / θ")
    else:
        bottom[0].set(title="Mass deficit per unit span",ylabel="ρ U δ*  (kg m⁻¹ s⁻¹)")
    bottom[0].legend(frameon=False,fontsize=9)
    bottom[1].set(title="Drag vs. extrapolation station",ylabel="Estimated CD × 10⁴")
    for ax in bottom:
        ax.set_xlabel("Distance aft of trailing edge / chord")
    for ax in axes.flat:
        ax.grid(alpha=.2)
    note = ("Top panels use "+("energy transport." if pairs[0][0]["wake_method"]=="energy_shear_lag"
                               else "prescribed decay."))
    fig.supxlabel(note+" Lower panels show centered (solid) and shifted (dashed) grids.",
                  fontsize=10)
    plotting.save(fig,path)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solve",type=Path)
    parser.add_argument("--audit",type=Path,nargs="+",help="completed unfiltered paired campaigns")
    parser.add_argument("--plot",type=Path)
    args = parser.parse_args()
    if args.audit:
        pairs = [audit(root) for root in args.audit]
        if args.plot:
            plot(pairs,args.plot)
    else:
        with TemporaryDirectory() as root:
            check_solver(args.solve.resolve(),Path(root))
