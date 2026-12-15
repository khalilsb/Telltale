"""Check the C++ viscous wake join against surface integrals and mapped speeds."""
import csv
import json
from pathlib import Path
import subprocess

import numpy as np


def evaluate(verify,case,curves):
    """Use the same native join for saved numerical and analytic-speed layers."""
    c = case["reference"]["length"]
    area = case["reference"]["area"]
    rho = case["freestream"]["density"]
    u_inf = case["freestream"]["speed"]
    data = dict(density=rho,freestream_speed=u_inf,reference_area=area)
    mass = momentum = delta_sum = 0.
    for side in ("upper","lower"):
        _,u,t,d = curves[side][-1]
        theta,delta = c*t,c*d
        data[side] = dict(edge_speed=u,momentum_thickness=theta,displacement_thickness=delta)
        mass += rho*u*delta
        momentum += rho*u**2*theta
        delta_sum += delta
    proc = subprocess.run([verify,"--wake-inlet"],input=json.dumps(data),text=True,capture_output=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    result = json.loads(proc.stdout)
    w = result["inlet"]
    speed = w["edge_speed"]
    np.testing.assert_allclose([rho*speed*w["displacement_thickness"],
                                rho*speed**2*w["momentum_thickness"],w["displacement_thickness"]],
                               [mass,momentum,delta_sum],rtol=2e-13,atol=0.)
    # Re-express Squire-Young in terms of the local momentum deficit.
    local = momentum/(0.5*rho*u_inf**2*area)
    estimate = local*(speed/u_inf)**((1+mass*speed/momentum)/2)
    np.testing.assert_allclose([result["inlet_momentum_coefficient"],result["drag_wake_momentum"]],
                               [local,estimate],rtol=2.e-13,atol=0.)
    return result


def momentum_errors(folder,case):
    """Integrate d(rho U² theta) = tau_w ds - rho U delta* dU along each branch."""
    with (folder/"boundary_layer.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    errors = {}
    nu = case["freestream"]["dynamic_viscosity"]/case["freestream"]["density"]
    for side in ("upper","lower"):
        branch = [p for p in rows if p["branch"]==side]
        start = next(i for i,p in enumerate(branch) if p["regime"]=="turbulent")
        s,u,theta,delta,cf = np.array([[float(p[k] or 0.) for k in
            ("s","edge_speed","momentum_thickness","displacement_thickness","cf")] for p in branch]).T
        # The trip CSV row has turbulent shear. Recover its laminar left
        # limit for the last upstream trapezoid using the incoming gradient.
        g = (u[start]-u[start-1])/(s[start]-s[start-1])
        t = theta[start]
        tau = .5*u**2*cf
        downstream = np.trapezoid(tau[start:],s[start:])
        tau[start] = nu*u[start]/t*(.225+(delta[start]/t-1)*t**2*g/nu)
        shear = np.trapezoid(tau[:start+1],s[:start+1])+downstream
        gradient = np.trapezoid(u*delta,u)
        errors[side] = float((shear-gradient)/(u[-1]**2*theta[-1])-1)
    return errors


def check_wakes(verify,root,ref,solutions,reuse):
    first = next(iter(solutions))
    def directory(key):
        n,p,k = key
        return root/f"{p}-{n}-stride-{k}"

    baseline = json.loads(directory(first).with_suffix(".json").read_text())
    exact = evaluate(verify,baseline,ref)
    records = []
    for key,(curves,_) in solutions.items():
        n,p,k = key
        folder = directory(key)
        case = json.loads(folder.with_suffix(".json").read_text())
        report = evaluate(verify,case,curves)
        result = json.loads((folder/"result.json").read_text())
        coeff = result["coefficients"]
        if not reuse or "drag_wake_momentum" in coeff or (folder/"viscous_wake.json").exists():
            assert "one_way_squire_young_at_trailing_edge" in result["validity_flags"]
            saved = json.loads((folder/"viscous_wake.json").read_text())
            for field in ("mass_defect","momentum_defect","shape_factor","edge_speed"):
                np.testing.assert_allclose(report["inlet"][field],saved["inlet"][field],rtol=2e-13)
            np.testing.assert_allclose([coeff["drag_wake_momentum"],saved["drag_wake_momentum"]],
                                       report["drag_wake_momentum"],rtol=2e-13)
        errors = momentum_errors(folder,case)
        assert max(map(abs,errors.values())) < .005, (key,errors)
        records.append(dict(grid=n,placement=p,stride=k,surface_errors=errors,**report))
    for placement in ("centered","shifted"):
        full = [r for r in records if r["placement"]==placement and r["stride"]==1]
        for key in ("drag_wake_momentum","inlet_momentum_coefficient"):
            errors = [abs(r[key]/exact[key]-1) for r in full]
            assert np.all(np.diff(errors)<0), (placement,key,errors)
    summary = dict(analytic=exact,runs=records)
    (root/"wake_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
    return summary


def plot_wakes(summary,path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig,axes = plt.subplots(1,2,figsize=(10.5,4.6),layout="constrained")
    fig.suptitle("Fixed-trip wake at 1° incidence, Re = 4 million",weight="bold")
    for ax,key,title in zip(axes,("inlet_momentum_coefficient","drag_wake_momentum"),
                           ("Trailing-edge momentum deficit","Squire–Young drag estimate")):
        target = summary["analytic"][key]
        for placement,color,marker in (("centered","#315c91","o"),("shifted","#b45422","s")):
            rows = [r for r in summary["runs"] if r["placement"]==placement and r["stride"]==1]
            grid = [r["grid"] for r in rows]
            ax.plot(range(len(rows)),[100*(r[key]/target-1) for r in rows],ls="-",marker=marker,
                    color=color,label=placement.capitalize(),ms=6,markerfacecolor="white")
        ax.axhline(0,color="#147266",lw=1.2,ls="--")
        ax.set_title(title)
        ax.set_xlabel("Cells per axis")
        ax.set_xticks(range(len(grid)),grid)
        ax.set_ylim(top=.12*abs(ax.get_ylim()[0]))
        ax.margins(x=.12)
        ax.text(.5,.96,f"Mapped-speed reference   {target:.7f}",ha="center",va="top",
                transform=ax.transAxes,color="#116252",fontsize=9)
        ax.grid(axis="y",alpha=.2)
        ax.spines[["top","right"]].set_visible(False)
    axes[0].set_ylabel("Difference from mapped-speed reference (%)")
    fig.legend(*axes[0].get_legend_handles_labels(),loc="outside lower center",ncol=2,frameon=False)
    path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path,dpi=160)
    plt.close(fig)
