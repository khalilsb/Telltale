"""Measure the raw displacement gradient across a prescribed transition."""
import argparse
import json
from pathlib import Path

import numpy as np

from channel import HEIGHT, NU, TRIP, U, reference, solve


def profile(x,values):
    mid = (x[1:]+x[:-1])/2
    gradient = np.diff(values["speed"]*values["delta_star"])/np.diff(x)/U
    return mid,gradient


def peak(x,values):
    mid,gradient = profile(x,values)
    return float(max(abs(gradient[(mid>=TRIP)&(mid<TRIP+.14)])))


def campaign(exe,stress):
    rows,profiles = [],{}
    for length in (0.,.01,.02):
        for n in (80,160,320,640,1280,2560,5120):
            if n==5120 and not stress:
                continue
            x = np.arange(n+1)/n
            u = np.full_like(x,U)
            plate,_ = solve(exe,x,u,length=length)
            ref = reference(x,0.,length)
            error = float(max(max(abs(plate[k][1:]/ref[k][1:]-1)) for k in ref))
            assert error<2.e-5,error
            downstream = x>=TRIP
            drag = 2*np.sqrt(.45*NU*TRIP/U)+np.trapezoid(plate["cf"][downstream],x[downstream])
            gap = float(abs(drag/(2*plate["theta"][-1])-1))
            row = dict(length=length,n=n,plate=peak(x,plate),reference_error=error,
                       drag_error=gap,theta_exit=float(plate["theta"][-1]))
            try:
                channel,history = solve(exe,x,u,np.full_like(x,HEIGHT),length)
            except RuntimeError as exc:
                # Report known stress-test limits, never count them as converged.
                if n!=5120 or str(exc).strip() not in {
                    "fixed-trip channel did not converge","laminar separation during transition"
                }:
                    raise
                row.update(channel=None,failure=str(exc).strip())
            else:
                row.update(channel=peak(x,channel),steps=len(history),wall=float(history[-1,0]),
                           continuity=float(history[-1,1]))
            if n==2560:
                assert gap<2.e-5,gap
                if length:
                    for k in ("plate","channel"):
                        assert abs(row[k]/rows[-1][k]-1)<.005
                profiles[length] = profile(x,plate)
            rows.append(row)
    for key in ("plate","channel"):
        abrupt,short,long = [r[key] for r in rows if r["n"]==2560]
        assert 0<long<short<.1*abrupt
    return rows,profiles


def plot(rows,profiles,path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig,(left,right) = plt.subplots(1,2,figsize=(10.4,4.4),layout="constrained")
    fig.suptitle("Wall response to prescribed transition  •  Re = 4 million",weight="bold")
    for (length,(mid,g)),color in zip(profiles.items(),("#a63c25","#226da3","#008370")):
        label = f"L = {length:g} m" if length else "Abrupt"
        local = (mid>.19)&(mid<.28)
        left.plot(mid[local],g[local],color=color,label=label,lw=2)
        data = [r for r in rows if r["length"]==length]
        for key,style in (("plate","o-"),("channel","x--")):
            right.loglog([r["n"] for r in data],[r[key] for r in data],style,
                         color=color,ms=5,lw=1.5)
    left.set(xlim=(.195,.27),xlabel="Plate distance (m)",ylabel="(1/U∞) d(Uδ*)/ds",
             title="Signed gradient at 2,560 intervals")
    left.axvline(TRIP,ls=":",color=".4")
    left.legend(frameon=False,loc="lower right")
    right.set(xlabel="Intervals per metre",ylabel="Peak absolute gradient",
              title="First 0.14 m after the trip")
    right.plot([],[],"o-",color=".3",label="Plate")
    right.plot([],[],"x--",color=".3",label="Channel")
    right.legend(frameon=False)
    ticks = [r["n"] for r in rows if not r["length"]]
    right.set_xticks(ticks,labels=ticks)
    right.minorticks_off()
    failures = sum("failure" in r for r in rows)
    if failures:
        fig.supxlabel(f"At 5,120 intervals, {failures} of 3 channel runs failed. Failed runs are omitted.",
                      fontsize=10,color="#923722")
    for ax in (left,right):
        ax.grid(alpha=.18)
        ax.spines[["right","top"]].set_visible(False)
    fig.savefig(path,dpi=170)
    plt.close(fig)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verify",type=Path)
    parser.add_argument("--stress",action="store_true",help="include the 5,120-interval diagnostic")
    parser.add_argument("--plot",type=Path)
    args = parser.parse_args()
    results,curves = campaign(args.verify,args.stress)
    print(json.dumps(results,indent=2,allow_nan=False))
    if args.plot:
        plot(results,curves,args.plot)
