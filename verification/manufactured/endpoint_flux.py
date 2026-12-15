"""Verify flux transfer across a moving attached endpoint on fixed wall panels."""
import argparse
import _aeroflow  # noqa: F401
from aeroflow import plotting
from aeroflow.checks import check, order
from bisect import bisect_right
import csv
import json
import math
from pathlib import Path
import subprocess


WIDTH = 3/16
LEVELS = (32, 64, 128, 256, 512, 1024, 2048)
# Include exact face coincidences as well as off-grid endpoints.
POSITIONS = [3/8 + j/256 for j in range(-8, 9)]


def attached(s):
    return 0.12 + 0.7*s + 0.35*s*s + 0.12*s**3


def derivative(s, end, gain, region):
    if region == "attached":
        return 0.7 + 0.7*s + 0.36*s*s
    if region == "plateau":
        return 0.
    t = (s-end)/WIDTH
    slope = 0.7 + 0.7*end + 0.36*end*end
    return slope*(1-4*t+3*t*t) + 6*gain/WIDTH*t*(1-t)


def exact_mean(a, b, end, gain):
    # Simpson is exact for the quadratic derivative on each smooth piece.
    cuts = [a] + [s for s in (end,end+WIDTH) if a < s < b] + [b]
    mass = 0.
    for left, right in zip(cuts, cuts[1:]):
        mid = (left+right)/2
        region = "attached" if mid < end else "bridge" if mid < end+WIDTH else "plateau"
        d = [derivative(s,end,gain,region) for s in (left,mid,right)]
        mass += (right-left)*(d[0]+4*d[1]+d[2])/6
    return mass/(b-a)


def profile(n, end, gain, edges):
    count = n//2
    stations = [end*(r/count + 0.08*math.sin(math.tau*r/count)/math.tau) for r in range(count+1)]
    stations[-1] = end
    return dict(stations=stations, defect=[attached(s) for s in stations],
                face_edges=edges, plateau_start=end+WIDTH, plateau_defect=attached(end)+gain)


def native(exe, profiles):
    result = subprocess.run([exe, "--endpoint-flux"], input=json.dumps(profiles),
                            capture_output=True, text=True, check=True)
    return json.loads(result.stdout)


def cutoff_defect(s, stations, values):
    if s >= stations[-1]:
        return values[-1]
    i = bisect_right(stations,s)-1
    return values[i]+(values[i+1]-values[i])*(s-stations[i])/(stations[i+1]-stations[i])


def run(exe):
    summary, curves = [], {}
    for n in LEVELS:
        max_error = motion_error = mass_error = cutoff_error = 0.
        for shift in (0., 0.37):
            edges = [0.] + [(i+shift)/n for i in range(1,n)] + [1.]
            for gain in (0., 0.045):
                batch = [profile(n,end,gain,edges) for end in POSITIONS]
                previous_error = None
                for end, item, flux in zip(POSITIONS,batch,native(exe,batch),strict=True):
                    mean = [-f/(b-a) for f,a,b in zip(flux,edges[:-1],edges[1:],strict=True)]
                    reference = [exact_mean(a,b,end,gain) for a,b in zip(edges,edges[1:])]
                    error = [v-r for v,r in zip(mean,reference)]
                    max_error = max(max_error,max(map(abs,error)))
                    if previous_error is not None:
                        motion_error = max(motion_error,max(abs(a-b) for a,b in zip(error,previous_error)))
                    previous_error = error
                    mass_error = max(mass_error,abs(math.fsum(flux) + attached(end)+gain-attached(0)))
                    if gain==0.:
                        control = [cutoff_defect(s,item["stations"],item["defect"]) for s in edges]
                        hard = [(r-l)/(b-a) for l,r,a,b in zip(control,control[1:],edges,edges[1:])]
                        assert abs(math.fsum((b-a)*v for a,b,v in zip(edges,edges[1:],hard))-
                                   (attached(end)-attached(0)))<1e-13
                        cutoff_error = max(cutoff_error,max(abs(v-r) for v,r in zip(hard,reference)))
                        if n==128 and end==3/8 and shift:
                            curves = dict(edges=edges,exact=reference,continued=mean,cutoff=hard,end=end)
        summary.append(dict(panels=n, max_mean_flux_error=max_error, max_motion_error=motion_error,
                            max_mass_error=mass_error, cutoff_max_mean_flux_error=cutoff_error))
    # Near-join probes independently check both one-sided flux densities.
    end = 3/8
    eps = 1e-6
    p = end+WIDTH
    edges = [0.,end-eps,end,end+eps,p-eps,p,p+eps,1.]
    item = profile(128,end,0.045,edges)
    flux, = native(exe,[item])
    means = [-f/(b-a) for f,a,b in zip(flux,edges[:-1],edges[1:],strict=True)]
    secant = (item["defect"][-1]-item["defect"][-2])/(end-item["stations"][-2])
    assert abs(means[1]-secant)<1e-8 and abs(means[2]-secant)<2e-5
    assert abs(means[4])<2e-5 and means[5]==0.
    for invalid in (dict(plateau_start=end), dict(plateau_start=2.), dict(defect=[0.])):
        proc = subprocess.run([exe,"--endpoint-flux"],input=json.dumps([item | invalid]),
                              text=True,capture_output=True)
        assert proc.returncode!=0 and not proc.stdout
    order("Moving endpoint: peak mean flux error", [r["panels"] for r in summary],
          [r["max_mean_flux_error"] for r in summary])
    check("Endpoint transfer: worst mass error", max(r["max_mass_error"] for r in summary), below=1e-13)
    for coarse,fine in zip(summary,summary[1:]):
        assert fine["max_mean_flux_error"] < 0.65*coarse["max_mean_flux_error"]
    assert summary[-1]["max_motion_error"] < 0.2*summary[0]["max_motion_error"]
    assert summary[-1]["cutoff_max_mean_flux_error"] > 0.5
    return summary, curves


def plot(summary, curves, path):
    plt = plotting.pyplot()
    fig, axes = plt.subplots(1,2,figsize=(10,4.2),layout="constrained")
    fig.suptitle("Mass-defect transfer across a moving attached endpoint")
    for key, label, color, style in (("exact","Manufactured reference","#222222","-"),
                                     ("continued","Cubic continuation",plotting.TEAL,"--"),
                                     ("cutoff","Zero downstream flux",plotting.ORANGE,":")):
        axes[0].stairs(curves[key],curves["edges"],baseline=None,label=label,color=color,linestyle=style)
    axes[0].axvline(curves["end"],color="#777777",lw=0.8)
    axes[0].set(xlim=(0.32,0.6),xlabel="Surface distance",ylabel="Panel mean defect derivative",
                title="Equal endpoint mass budget · 128 panels")
    for key,label,color in (("max_mean_flux_error","Cubic continuation",plotting.TEAL),
                            ("cutoff_max_mean_flux_error","Zero downstream flux",plotting.ORANGE)):
        axes[1].loglog(LEVELS,[r[key] for r in summary],"o-",label=label,color=color)
    axes[1].set(xlabel="Wall panels",ylabel="Maximum panel mean error",title="Grid refinement")
    axes[1].set_xticks(LEVELS,labels=[str(n) for n in LEVELS],minor=False)
    for ax in axes:
        ax.legend(fontsize=8)
        ax.grid(alpha=0.22)
    plotting.save(fig,path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("--out",type=Path)
    parser.add_argument("--plots",action="store_true")
    args = parser.parse_args()
    if args.plots and not args.out:
        parser.error("--plots requires --out")
    summary, curves = run(args.executable.resolve())
    print(json.dumps(summary,indent=2))
    if args.out:
        args.out.mkdir(parents=True)
        with (args.out/"comparison.csv").open("w",newline="",encoding="utf-8") as dst:
            w = csv.DictWriter(dst,fieldnames=summary[0])
            w.writeheader()
            w.writerows(summary)
        if args.plots:
            plot(summary,curves,args.out/"moving-endpoint-flux.png")
