"""Independent flux-form checks of turbulent surface energy and shear transport."""
import argparse
from math import exp, log, log10, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import _aeroflow  # noqa: F401
from aeroflow.checks import check
from channel import U, NU, TRIP, solve


def reference(x,slope,length):
    """Integrate U²θ, H* and U²cτ for piecewise linear external speed."""
    theta0 = sqrt(.45*NU*TRIP/U)

    def energy(h,re):
        h0 = min(4.,3+400/re)
        c = 4/max(re,200.)
        return 1.5+c+1.5*(.5-c)*((h0-h)/(h0-1))**2/(h+.5)

    def fit(h,hs,re):
        slip = min(.98,hs/2*(1-(h-1)/(.75*h)))
        eq = hs*(h-1)*(h-1-18/re)**2/(2*6.7**2*.75*(1-slip)*h**3)
        cf = (.3*exp(-1.33*h)*max(log10(re),1.303)**(-1.74-.31*h)
              +.00011*(tanh(4-h/.875)-1))
        return slip,eq,cf

    def model(s,y):
        p,hs,t = y
        v = U+slope*(s-TRIP)
        theta,ct,re = p/v**2,t/v**2,p/(v*NU)
        h = brentq(lambda z:energy(z,re)-hs,1.,min(4.,3+400/re))
        slip,eq,cf = fit(h,hs,re)
        wall = cf*slip/hs*(1+tanh((h-1)*log(re)/2.1))/2
        outer = (2*ct*(.995-slip)+.3*(.995-slip)**2/re)/hs
        di = max(wall+outer,(.00205*(4-h)**5.5+.207)/re)
        uq = (.5*cf-((h-1-18/re)/(6.7*h))**2)/(.75*h*theta)
        delta = min((3.15+1.72/(h-1)+h)*theta,12*theta)
        mean_h,mean_cf = h,cf
        if s<TRIP+6*length:
            # Exact continuation of the Thwaites velocity integral.
            integral = U**5*TRIP+((v**6-U**6)/(6*slope) if slope else U**5*(s-TRIP))
            q = .45*integral/v**6
            lam = slope*q
            hl = 2.088+.0731/(lam+.14) if lam<0 else 2.61-3.75*lam+5.24*lam**2
            cfl = 2*NU*(.225+(hl-1)*lam)/(v*sqrt(NU*q))
            weight = exp(-.412*((s-TRIP)/length)**2)
            mean_h,mean_cf = h+weight*(hl-h),cf+weight*(cfl-cf)
        dp = .5*v**2*mean_cf-mean_h*slope*p/v
        dhs = hs*((di-.5*cf)/theta+(h-1)*slope/v)
        dt = t*(5.6*(sqrt(eq)-sqrt(ct))/(delta*.75*(1+slip))+2*uq)
        return [dp,dhs,dt],[theta,mean_h,mean_cf,hs,ct]

    re0 = U*theta0/NU
    hs0 = energy(2.61,re0)
    eq0 = fit(2.61,hs0,re0)[1]
    ct0 = eq0*(1.8*exp(-3.3/1.61))**2
    sol = solve_ivp(lambda s,y:model(s,y)[0],(TRIP,1.),[U**2*theta0,hs0,U**2*ct0],
                    method="DOP853",t_eval=x,rtol=1.e-11,atol=1.e-14)
    assert sol.success
    values = np.array([model(s,y)[1] for s,y in zip(x,sol.y.T)])
    if length:  # Report incoming laminar values on the trip row.
        values[0,1:3] = 2.61,theta0/TRIP
    return values


def benchmark(exe):
    keys = ("theta","H","cf","energy_shape","shear_coefficient")
    for slope in (0.,5.,-3.):
        for length in (0.,.01):
            x = np.arange(321)/320
            u = U+slope*np.maximum(0,x-TRIP)
            branch,_ = solve(exe,x,u,length=length,model="energy_shear_lag")
            assert np.isnan(branch["shear_coefficient"][x<TRIP]).all()
            actual = np.column_stack([branch[k][x>=TRIP] for k in keys])
            expected = reference(x[x>=TRIP],slope,length)
            error = np.max(abs(actual/expected-1),axis=0)
            print("slope",slope,"length",length,"peak relative errors",error)
            check(f"Slope {slope:+g}, ramp {length:g}: peak error against the reference ODE, relative", np.max(error), below=1.e-5)
            if slope==0 and length:
                m = x>=TRIP
                drag = 2*actual[0,0]+np.trapezoid(branch["cf"][m],x[m])
                assert abs(drag/(2*actual[-1,0])-1)<1.e-4


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verify",type=Path)
    benchmark(parser.parse_args().verify)
