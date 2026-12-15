"""Independent incompressible energy / shear-lag verification in flux variables."""
import argparse
import json
from math import exp, log, sqrt
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def energy(h,re):
    h0 = min(3+400/re,4.)
    c = 4/max(re,200.)
    return 1.5+c+1.5*(.5-c)*((h0-h)/(h0-1))**2/(h+.5)


def terms(h,theta,re,hs):
    slip = min(.99995,hs/2*(1-(h-1)/(.75*h)))
    eq = hs*(h-1)**3/(2*6.7**2*.75*(1-slip)*h**3)
    uq = -((h-1)/(6.7*.9*h))**2/(.75*h*theta)
    thickness = min((3.15+h+1.72/(h-1))*theta,12*theta)
    return slip,eq,uq,thickness


def reference(s,u,theta0,h0,nu,initial_shear_ratio=1.,inlet_shear=None):
    """Integrate U²θ, U³θH* and U²cτ. Invert the shape fit by bracketing."""
    re0 = theta0*u[0]/nu
    hs0 = energy(h0,re0)
    initial = terms(h0,theta0,re0,hs0)[1] if inlet_shear is None else inlet_shear
    initial *= initial_shear_ratio
    y = [u[0]**2*theta0,u[0]**3*theta0*hs0,u[0]**2*initial]

    def model(v,state):
        p,e,t = state
        theta,hs,ct = p/v**2,e/(p*v),t/v**2
        re = p/(v*nu)
        h = brentq(lambda x:energy(x,re)-hs,1.,min(3+400/re,4.))
        slip,eq,uq,thickness = terms(h,theta,re,hs)
        outer = 2*ct*(.995-slip)/hs
        stress = .3*(.995-slip)**2/(hs*re)
        floor = 2.2*(1-1/h)**2/(h*hs*re)
        di = max(outer+stress,floor)
        shear_rate = 5.6*(sqrt(eq)-.9*sqrt(ct))/(thickness*.75*(1+slip))+2*uq
        return (theta,h,hs,ct,di),shear_rate

    rows = [model(u[0],y)[0]]
    for a,b,ds in zip(u,u[1:],np.diff(s)):
        g = log(b/a)/ds
        def rhs(x,state):
            (theta,h,_,_,di),rate = model(a*exp(g*x),state)
            return [-h*g*state[0],di*state[1]/theta,rate*state[2]]
        sol = solve_ivp(rhs,(0.,ds),y,method="DOP853",rtol=2.e-11,atol=1.e-15)
        assert sol.success
        y = sol.y[:,-1]
        rows.append(model(b,y)[0])
    return np.array(rows)


def compare(report,inlet_shear=None):
    data = report["downstream"]
    assert data["method"]=="energy_shear_lag"
    rows = [report["inlet"],*data["stations"]]
    keys = ["momentum_thickness","shape_factor","energy_shape","shear_coefficient","dissipation_ratio"]
    actual = np.array([[r[k] for k in keys] for r in rows])
    u = np.array([r["edge_speed"] for r in rows])
    s = np.arange(len(rows))*data["spacing"]
    assert (inlet_shear is not None)==(data["shear_initialization"]=="surface_match")
    expected = reference(s,u,*actual[0,:2],data["kinematic_viscosity"],inlet_shear=inlet_shear)
    np.testing.assert_allclose(actual,expected,rtol=2.e-7,atol=0.)
    return float(np.max(abs(actual/expected-1)))


def inlet_sensitivity(root):
    """Perturb c_tau at fixed edge speeds to isolate the wake initialization."""
    for placement in ("centered","shifted"):
        history, = root.glob(f"{placement}-*-w0/history.json")
        run = json.loads(history.read_text())
        assert run["status"]=="criteria_met"
        step = run["history"][-1]["step"]
        report = json.loads((history.parent/f"step-{step:02d}"/"viscous_wake.json").read_text())
        inlet,wake = report["inlet"],report["downstream"]
        matched = inlet["shear_coefficient"] if wake["shear_initialization"]=="surface_match" else None
        compare(report,matched)
        u = np.array([r["edge_speed"] for r in [inlet,*wake["stations"]]])
        s = np.arange(len(u))*wake["spacing"]
        for factor in (.75,1.,1.25):
            path = reference(s,u,inlet["momentum_thickness"],inlet["shape_factor"],
                             wake["kinematic_viscosity"],factor,matched)
            theta,h = path[-1,:2]
            cd = 2*theta/report["reference_area"]*(u[-1]/report["freestream_speed"])**((h+5)/2)
            if factor==1.:
                np.testing.assert_allclose(cd,run["history"][-1]["wake_exit_drag"],rtol=2.e-7)
            print(f"{placement}  fixed edge speeds  shear ratio {factor:g}  exit H {h:.6f}  CD {cd:.9f}")


def benchmark(exe):
    speed,theta,h = 40.,.005,1.48
    side = dict(edge_speed=speed,momentum_thickness=theta/2,displacement_thickness=h*theta/2)
    request = dict(upper=side,lower=side,density=1.2,freestream_speed=speed,reference_area=1.)
    for slope in (0.,.08,-.03):
        ends = []
        for n in (8,32,128):
            u = speed*np.exp(slope*np.arange(1,n+1)/n)
            request["transport"] = dict(spacing=.5/n,kinematic_viscosity=1.e-5,edge_speed=u.tolist())
            proc = subprocess.run([exe,"--wake-inlet"],input=json.dumps(request),text=True,capture_output=True)
            assert proc.returncode==0,proc.stderr
            report = json.loads(proc.stdout)
            error = compare(report)
            path = report["downstream"]["stations"]
            if slope==0:
                np.testing.assert_allclose([r["momentum_thickness"] for r in path],theta,rtol=1.e-13)
                assert np.all(np.diff([h]+[r["shape_factor"] for r in path])<0)
                assert np.all(np.diff([report["inlet"]["energy_shape"]]+[r["energy_shape"] for r in path])>0)
            ends.append(path[-1]["drag_extrapolated"])
            print(f"log speed change {slope:+g}  intervals {n:3}  peak relative error {error:.3g}")
        np.testing.assert_allclose(ends,ends[0],rtol=1.e-8)
    for invalid in (dict(spacing=0.),dict(kinematic_viscosity=-1.),dict(edge_speed=[0.])):
        bad = dict(request,transport={**request["transport"],**invalid})
        proc = subprocess.run([exe,"--wake-inlet"],input=json.dumps(bad),text=True,capture_output=True)
        assert proc.returncode!=0 and not proc.stdout
    # At this Reynolds number H=3.5 is on the far side of the fit minimum.
    detached = dict(side,displacement_thickness=3.5*theta/2)
    bad = dict(request,upper=detached,lower=detached)
    proc = subprocess.run([exe,"--wake-inlet"],input=json.dumps(bad),text=True,capture_output=True)
    assert proc.returncode!=0 and "energy branch" in proc.stderr


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verify",type=Path)
    parser.add_argument("--inlet-sensitivity",type=Path,help="paired transported wake campaign")
    args = parser.parse_args()
    benchmark(args.verify)
    if args.inlet_sensitivity:
        inlet_sensitivity(args.inlet_sensitivity)
