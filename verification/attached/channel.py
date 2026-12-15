"""Verify the native fixed-trip layer and conservative channel feedback."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import solve_ivp

import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.boundary_layer import blasius_flat_plate
from aeroflow.checks import check, order

U, NU, RHO, TRIP, HEIGHT = 40., 1e-5, 1.2, 0.2, 0.15


def reference(x, slope, length=0.):
    """Integrate theta and H1 directly, independently of the C++ volume-flow state."""
    theta = np.sqrt(0.45*NU*x/U)
    h = np.full_like(x, 2.61)
    cf = np.full_like(x, np.nan)
    cf[1:] = theta[1:]/x[1:]
    turbulent = x >= TRIP
    h1_initial = 3.3+1.5501/(2.61-0.6778)**3.064

    def closure(s, momentum, h1):
        speed = U+slope*(s-TRIP)
        low = 1.1+(0.8234/(h1-3.3))**(1/1.287)
        high = 0.6778+(1.5501/(h1-3.3))**(1/3.064)
        shape = np.where(low<=1.6,low,np.maximum(high,1.6))
        friction = 0.246/(10**(0.678*shape)*(speed*momentum/NU)**0.268)
        if length:
            # Independent flat-plate conditional solution under uniform U.
            assert slope==0
            fraction = np.where(s>=TRIP+6*length,1.,1-np.exp(-.412*((s-TRIP)/length)**2))
            shape = 2.61+(shape-2.61)*fraction
            laminar = np.sqrt(.45*NU/(U*s))
            friction = laminar+(friction-laminar)*fraction
        return speed, shape, friction

    def rhs(s,y):
        momentum,h1 = y
        speed,shape,friction = closure(s,momentum,h1)
        dtheta = friction/2-(2+shape)*momentum*slope/speed
        dh1 = (0.0306/(h1-3)**0.6169-h1*dtheta)/momentum-h1*slope/speed
        return dtheta, dh1

    sol = solve_ivp(rhs, (TRIP,x[-1]), [np.sqrt(0.45*NU*TRIP/U),h1_initial],
                    method="DOP853", t_eval=x[turbulent], rtol=1.e-11, atol=[1.e-15,1.e-12])
    assert sol.success
    theta[turbulent] = sol.y[0]
    _,h[turbulent],cf[turbulent] = closure(sol.t,*sol.y)
    return dict(theta=theta, H=h, delta_star=theta*h, cf=cf)


def solve(exe,x,speed,height=None,length=0.,model="head"):
    data = dict(stations=x.tolist(), speed=speed.tolist(), trip=TRIP,
                density=RHO, kinematic_viscosity=NU,transition_length=length,turbulent_model=model)
    if height is not None:
        data["channel_height"] = height.tolist()
    proc = subprocess.run([exe,"--fixed-trip"],input=json.dumps(data),text=True,
                          capture_output=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    output = json.loads(proc.stdout)
    states = output["states"]
    values = {k:np.array([p[k] for p in states],dtype=float) for k in states[0]}
    np.testing.assert_array_equal(values["s"],x)
    np.testing.assert_array_equal(values["turbulent"],x>=TRIP+6*length)
    gamma = (x>=TRIP).astype(float)
    if length:
        gamma = 1-np.exp(-.412*(np.maximum(x-TRIP,0)/length)**2)
        gamma[x>=TRIP+6*length] = 1.
    np.testing.assert_allclose(values["intermittency"],gamma,atol=2e-15,rtol=0)
    assert np.all(values["cf"][1:]>0) and np.isnan(values["cf"][0])
    flux = np.array(output["cv_wall_flux"])
    defect = RHO*values["speed"]*values["delta_star"]
    np.testing.assert_allclose(flux,-np.diff(defect),atol=1e-14,rtol=0)
    assert abs(flux.sum()+defect[-1])<1e-13
    history = np.array([[r["wall"],r["continuity"]] for r in output["history"]])
    if height is not None:
        assert 1<len(history)<=120 and max(history[-1])<=1e-10
        balance = np.diff(RHO*values["speed"]*height)+flux
        assert max(abs(balance)/(RHO*U*np.diff(x)))<=1.01e-10
        np.testing.assert_allclose(values["speed"]*(height-values["delta_star"]),
                                   U*height[0],atol=1e-9,rtol=0)
    return values,history


def campaign(exe):
    summary = []
    for n in (40,80,160,320):
        x = np.arange(n+1)/n
        speed = np.full_like(x,U)
        ref = reference(x,0.)
        flat,_ = solve(exe,x,speed)
        lam = (x>0)&(x<TRIP)
        exact = blasius_flat_plate(x[lam], speed_edge=U, density_edge=RHO, dynamic_viscosity=NU*RHO)
        for key,value,tolerance in (("theta",exact.momentum_thickness,.011),
                                    ("delta_star",exact.displacement_thickness,.018),
                                    ("H",exact.shape_factor,.008),
                                    ("cf",exact.skin_friction_coefficient,.011)):
            np.testing.assert_allclose(flat[key][lam], value, rtol=tolerance,atol=0)
        error = 0.
        for slope in (0.,5.,-3.):
            solution = flat if slope==0 else solve(exe,x,speed+slope*np.maximum(0,x-TRIP))[0]
            target = ref if slope==0 else reference(x,slope)
            for key in target:
                error = max(error,float(max(abs(solution[key][1:]/target[key][1:]-1))))
        check(f"{n} intervals: peak error against the reference ODE, relative", error, below=2e-5)
        # Integrate the singular laminar contribution analytically. The
        # downstream shear integral must recover the increase in 2 theta.
        turbulent = x>=TRIP
        drag = 2*np.sqrt(.45*NU*TRIP/U)+np.trapezoid(flat["cf"][turbulent],x[turbulent])
        drag_error = float(abs(drag/(2*flat["theta"][-1])-1))
        assert not summary or drag_error<summary[-1]["drag_error"]
        height = HEIGHT+ref["delta_star"]
        recovered,history = solve(exe,x,U*HEIGHT/height,height)
        uniform_error = float(max(abs(recovered["speed"]/U-1)))
        check(f"{n} intervals: recovered uniform speed, relative", uniform_error, below=2.e-7)
        straight,steps = solve(exe,x,speed,np.full_like(x,HEIGHT))
        assert straight["speed"][-1]>U
        summary.append(dict(intervals=n, reference_error=error, uniform_error=uniform_error, drag_error=drag_error,
                            manufactured_iterations=len(history), straight_iterations=len(steps),
                            straight_exit=float(straight["speed"][-1]),
                            wall=float(steps[-1,0]),continuity=float(steps[-1,1])))
    assert np.ptp([r["straight_exit"] for r in summary])<1e-5
    check("320 intervals: shear integral against 2 theta, relative", summary[-1]["drag_error"], below=3.e-4)
    order("Shear integral against 2 theta", [r["intervals"] for r in summary], [r["drag_error"] for r in summary])
    print(json.dumps(summary,indent=2))
    return x, flat, straight, ref, history, steps


def plot(path,x,flat,straight,ref,history,steps):
    plt = plotting.pyplot()

    fig,axes = plt.subplots(2,2,figsize=(10,6.8),layout="constrained")
    fig.suptitle("Attached boundary layer with a fixed trip at 20% of plate length",weight="bold")
    thickness,friction,velocity,convergence = axes.flat
    for k,label,color in (("delta_star","Displacement",plotting.TEAL),("theta","Momentum",plotting.BLUE)):
        thickness.plot(x,1000*flat[k],color=color,label=label)
        thickness.plot(x[::20],1000*ref[k][::20],"o",ms=4,mfc="white",color=color)
    thickness.set_ylabel("Boundary-layer thickness (mm)")
    thickness.legend(frameon=False)
    thickness.set_title("Independent integration shown as circles")
    for mask,label,color in ((x<TRIP,"Laminar",plotting.BLUE),(x>=TRIP,"Turbulent",plotting.TEAL)):
        friction.plot(x[mask],flat["cf"][mask]*1000,color=color,label=label)
    friction.set_ylabel("Local skin friction, 1,000 × $C_f$")
    friction.set_title("Skin friction along the flat plate")
    friction.legend(frameon=False)
    velocity.plot(x,straight["speed"],color=plotting.TEAL,label="Coupled")
    velocity.axhline(U,color="#758194",ls="--",label="Inviscid")
    velocity.set_title("Straight channel")
    velocity.set_ylabel("Edge speed (m/s)")
    velocity.legend(frameon=False)
    for ax in (thickness,friction,velocity):
        ax.axvline(TRIP,color="0.6",ls=":",lw=1)
        ax.set_xlabel("Distance along plate (m)")
        ax.set_xlim(0,1)
    for trace,label,color in ((history,"Manufactured",plotting.BLUE),(steps,"Straight",plotting.TEAL)):
        convergence.semilogy(np.arange(1,len(trace)+1),trace[:,0],color=color,label=label)
    convergence.axhline(1e-10,color=plotting.ORANGE,ls="--",label="Tolerance")
    convergence.set_title("Two-way channel feedback")
    convergence.set_ylabel("Maximum normalized wall mismatch")
    convergence.set_xlabel("Iteration")
    convergence.legend(frameon=False)
    for ax in axes.flat:
        ax.grid(axis="y",alpha=.2)
    plotting.save(fig,path)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verify",type=Path)
    parser.add_argument("--plot",type=Path)
    args=parser.parse_args()
    result=campaign(args.verify.resolve())
    if args.plot:
        plot(args.plot,*result)
