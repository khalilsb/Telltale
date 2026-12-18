"""Independent reference for the envelope e^N method on a Thwaites layer.

The amplification rate is XFOIL 6.99 DAMPL, transcribed in double precision.
The shape factor fed to it comes from Thwaites' lambda through one of three
closures. Two references are given: a closed form for power-law edges and a
tight-tolerance march on any smooth edge.

    python envelope_reference.py
"""
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from falkner_skan_table import read  # noqa: E402

TABLE = read(Path(__file__).resolve().parents[2]/"src"/"falkner_skan_table.hpp")
assert TABLE.shape==(600,5), TABLE.shape
LAMBDA_THWAITES, LAMBDA_EXACT, SHAPE = TABLE[:,2], TABLE[:,3], TABLE[:,4]
KINDS = ("falkner_skan_wedge","falkner_skan_lambda","thwaites_fit")
SEPARATION = -0.09
DGR = 0.08           # half width of the onset ramp in log10(Re_theta)


def critical(hk):
    """log10 of the critical Re_theta, DAMPL's GRCRIT."""
    hmi = 1/(np.asarray(hk,dtype=float)-1)
    return 2.492*hmi**0.43+0.7*(np.tanh(14*hmi-9.24)+1)


def dampl(hk, theta, re_theta):
    """XFOIL 6.99 DAMPL: envelope dN/ds. Zero below the ramp and where RT <= 0."""
    hk,theta,rt = np.broadcast_arrays(*(np.asarray(v,dtype=float) for v in (hk,theta,re_theta)))
    ax = np.zeros(hk.shape)
    grcrit = critical(hk)
    on = rt>0
    gr = np.full(hk.shape,-np.inf)
    gr[on] = np.log10(rt[on])
    on &= ~(gr<grcrit-DGR)
    hmi = 1/(hk[on]-1)
    rnorm = (gr[on]-(grcrit[on]-DGR))/(2*DGR)
    rfac = np.where(rnorm>=1,1.,3*rnorm**2-2*rnorm**3)
    arg = 3.87*hmi-2.52
    dadr = 0.028*(hk[on]-1)-0.0345*np.exp(-arg**2)
    af = -0.05+2.7*hmi-5.5*hmi**2+3.0*hmi**3
    ax[on] = af*dadr/theta[on]*rfac
    return ax[()] if ax.ndim==0 else ax


def shape(lam, kind="falkner_skan_wedge"):
    """Shape factor H from Thwaites' lambda."""
    lam = np.asarray(lam,dtype=float)
    if kind=="falkner_skan_wedge":
        return np.interp(lam,LAMBDA_THWAITES,SHAPE)
    if kind=="falkner_skan_lambda":
        return np.interp(lam,LAMBDA_EXACT,SHAPE)
    if kind=="thwaites_fit":
        lam = np.clip(lam,-0.1,0.1)
        return np.where(lam<0,2.088+0.0731/(lam+0.14),2.61-3.75*lam+5.24*lam**2)
    raise ValueError(kind)


# Closed form for U = C s^m, derived here independently.
# Thwaites: theta^2 U^6 = 0.45 nu int_0^s C^5 s^5m ds, so theta^2 = c2 nu s/U
# with c2 = 0.45/(1+5m), lambda = theta^2 U'/nu = c2 m, and
# Re_theta^2 = U^2 theta^2/nu^2 = c2 Re_x. Hence dRe_theta/ds = (1+m) Re_theta/(2s)
# and theta Re_theta = U theta^2/nu = c2 s, so
# dN/dRe_theta = AX ds/dRe_theta = (AX theta) 2 s/((1+m) theta Re_theta)
#              = 2 (AX theta)/((1+m) c2).
# AX theta = AF(H) DADR(H) RFAC(r) depends on Re_theta only through the ramp,
# so dN/dRe_theta = K RFAC(r(Re_theta)) with K = 2 AF DADR/((1+m) c2).
def _power_law(m, kind):
    c2 = 0.45/(1+5*m)
    H = float(shape(c2*m,kind))
    scale = 2/((1+m)*c2)
    g = float(critical(H))
    r0,r1 = 10**(g-DGR),10**(g+DGR)
    K = scale*float(dampl(H,1.,10*r1))
    rate = lambda R: scale*float(dampl(H,1.,R))
    ramp = quad(rate,r0,r1,epsabs=1e-14,epsrel=1e-13,limit=200)[0]

    def n_of(R):
        if R<=r0:
            return 0.
        if R<r1:
            return quad(rate,r0,R,epsabs=1e-14,epsrel=1e-13,limit=200)[0]
        return ramp+K*(R-r1)
    return c2,H,K,r0,r1,ramp,n_of


def closed_form(m, kind="falkner_skan_wedge", n_crit=9.):
    """Transition on U = C s^m.

    re_theta0 is the ramp onset 10^(GRCRIT - DGR), where N starts to grow.
    R_star is Re_theta at N = n_crit; re_x_tr = R_star^2/c2 is Re_x there.
    """
    c2,H,K,r0,r1,ramp,n_of = _power_law(m,kind)
    if ramp>=n_crit:
        R = brentq(lambda R: n_of(R)-n_crit,r0,r1,xtol=1e-14,rtol=4*np.finfo(float).eps)
    else:
        R = r1+(n_crit-ramp)/K
    return dict(H=H,re_theta0=r0,K=K,R_star=R,re_x_tr=R*R/c2)


def closed_form_n(m, re_x, kind="falkner_skan_wedge"):
    """N at Re_x = U s/nu on U = C s^m."""
    c2,*_,n_of = _power_law(m,kind)
    return n_of(np.sqrt(c2*re_x))


def reference_march(U, dU, nu, s_end, kind="falkner_skan_wedge", n_crit=9.):
    """March N(s) on a smooth edge with Thwaites' integral and DAMPL.

    theta^2 = 0.45 nu/U^6 int_0^s U^5 is evaluated by quadrature at every
    station, so it keeps full relative accuracy near a stagnation point.
    If U(0) = 0 the march starts at s0 = 1e-9 s_end, where Re_theta is far
    below onset, so N(s0) = 0 exactly; this avoids the 0/0 limit at s = 0.
    """
    s0 = 0. if U(0.)>0 else 1e-9*s_end

    def layer(s):
        u = U(s)
        if s==0:
            return u,0.,0.
        t2 = 0.45*nu*quad(lambda x: U(x)**5,0,s,epsabs=0,epsrel=1e-13,limit=200)[0]/u**6
        return u,np.sqrt(t2),t2*dU(s)/nu

    def rhs(s, y):
        u,theta,lam = layer(s)
        if theta==0:
            return [0.]
        return [float(dampl(shape(lam,kind),theta,u*theta/nu))]

    def crit(s, y):
        return y[0]-n_crit
    crit.direction = 1

    def sep(s, y):
        return layer(s)[2]-SEPARATION
    sep.direction = -1
    sep.terminal = True

    assert rhs(s0,[0.])[0]==0, "the march must start below the onset ramp"
    sol = solve_ivp(rhs,(s0,s_end),[0.],method="DOP853",rtol=1e-12,atol=1e-14,
                    dense_output=True,events=(crit,sep),max_step=s_end/1000)
    assert sol.success, sol.message
    s_crit = float(sol.t_events[0][0]) if len(sol.t_events[0]) else None
    s_sep = float(sol.t_events[1][0]) if len(sol.t_events[1]) else None
    n_sep = float(sol.y_events[1][0][0]) if s_sep is not None else None

    return dict(s_critical=s_crit,s_separation=s_sep,n_separation=n_sep,N=Dense(sol.sol,s0,sol.t[-1]),
                s_last=float(sol.t[-1]))


class Dense:
    """N(s) of a reference march, from its dense output: zero before s0, held after the last
    station. A class, not a closure, so a march run in a process pool can return it."""

    def __init__(self, sol, s0, last):
        self.sol, self.s0, self.last = sol, s0, last

    def __call__(self, s):
        s = np.asarray(s,dtype=float)
        n = self.sol(np.clip(s,self.s0,self.last))[0]
        return np.where(s<self.s0,0.,n)[()]


def _howarth_n(nu, kind, s):
    """N(s) on U = 1 - s by quadrature of the analytic Thwaites layer.

    The rate has kinks at every table row and at both ends of the onset
    ramp, so the quadrature is split there.
    """
    lam = lambda x: -0.075*((1-x)**-6-1)

    def layer(x):
        theta = np.sqrt(-nu*lam(x))
        return theta,(1-x)*theta/nu

    def rate(x):
        theta,rt = layer(x)
        return float(dampl(shape(lam(x),kind),theta,rt))
    rows = {"falkner_skan_wedge": LAMBDA_THWAITES,"falkner_skan_lambda": LAMBDA_EXACT}.get(kind,[])
    points = [0.,s]+[1-(1-L/0.075)**(-1/6) for L in rows if lam(s)<L<0]
    grid = np.linspace(1e-9,s,20001)
    for side in (-DGR,DGR):
        f = lambda x: np.log10(layer(x)[1])-critical(shape(lam(x),kind))-side
        v = np.array([f(x) for x in grid])
        points += [brentq(f,grid[i],grid[i+1],xtol=1e-15) for i in np.nonzero(np.diff(np.sign(v)))[0]]
    points = np.unique(points)
    return sum(quad(rate,a,b,epsabs=1e-15,epsrel=1e-13,limit=200)[0] for a,b in zip(points[:-1],points[1:]))


def main():
    print("Closed form on U = C s^m")
    for m in (0.,1.):
        for kind in KINDS:
            c = closed_form(m,kind)
            n = closed_form_n(m,c["re_x_tr"],kind)
            assert abs(n-9)<1e-9, n
            print(f"  m={m:g} {kind:20s} H={c['H']!r} re_theta0={c['re_theta0']!r} K={c['K']!r}"
                  f" R_star={c['R_star']!r} re_x_tr={c['re_x_tr']!r}")

    print("Howarth U = 1 - s")
    s_sep = 1-2.2**(-1/6)
    for nu in (1e-6,1e-7):
        for kind in KINDS:
            r = reference_march(lambda s: 1-s,lambda s: -1.,nu,0.2,kind)
            assert abs(r["s_separation"]/s_sep-1)<1e-10, r["s_separation"]
            check = _howarth_n(nu,kind,r["s_separation"])
            assert abs(r["n_separation"]-check)<=1e-8*max(1,check), (r["n_separation"],check)
            if r["s_critical"] is not None:
                assert abs(_howarth_n(nu,kind,r["s_critical"])-9)<=1e-8*9
            print(f"  nu={nu:g} {kind:20s} s_critical={r['s_critical']!r}"
                  f" s_separation={r['s_separation']!r} N_separation={r['n_separation']!r}"
                  f" (quadrature {check!r})")

    print("Power-law march against the closed form")
    worst = 0.
    for m in (0.,0.2):
        for kind in KINDS:
            c = closed_form(m,kind)
            nu = 0.5**(1+m)/c["re_x_tr"]
            dU = (lambda s: 0.*s) if m==0 else (lambda s,m=m: m*s**(m-1))
            r = reference_march(lambda s,m=m: s**m,dU,nu,1.,kind)
            s = r["s_critical"]
            err = s**(1+m)/nu/c["re_x_tr"]-1
            worst = max(worst,abs(err))
            print(f"  m={m:g} {kind:20s} s_critical={s!r} re_x={s**(1+m)/nu!r} relative error {err:.3e}")
    assert worst<1e-7, worst
    print(f"worst relative Re_x error {worst:.3e}: pass")


if __name__=="__main__":
    main()
