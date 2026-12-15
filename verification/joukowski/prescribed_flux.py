"""Verify prescribed panel-normal speeds in the native lifting-airfoil solve."""
import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from laminar import mapped
from reconstruction import records


def polygon(case):
    geom = case["geometry"]
    n = geom["panels"]
    vertices = [mapped(math.tau*i/n, geom) for i in range(n+1)]
    vertices[-1] = vertices[0]
    vertices[n//2] = complex(vertices[n//2].real, 0.)
    return vertices


def prescribed(case, vertices, net):
    """Sample a compact defect or a smooth step by its exact panel differences."""
    lengths = [abs(b-a) for a,b in zip(vertices, vertices[1:])]
    speeds = [0.]*len(lengths)
    chord = case["reference"]["length"]
    flow = case["freestream"]
    def defect(s):
        t = max(0., min(1., (s/chord-0.12)/0.43))
        f = t*t*(3-2*t) if net else 16*t*t*(1-t)**2
        return 0.0025*flow["density"]*flow["speed"]*chord*f
    s = 0.
    for i in reversed(range(len(lengths)//2)):
        a, s = s, s+lengths[i]
        speeds[i] = (defect(s)-defect(a))/(lengths[i]*flow["density"])
    return speeds


def check_ownership(case, vertices, dst, diag):
    grid = []
    for axis,n in enumerate(case["grid"]["cells"]):
        a,b = case["domain"]["lower"][axis],case["domain"]["upper"][axis]
        h = (b-a)/n
        grid.append([a-diag["center"][axis]+i*h for i in range(n+1)])
    y = grid[1]
    nearest = min(range(len(y)), key=lambda i: abs(y[i]))
    if abs(y[nearest]) < 1e-9*max(f[1]-f[0] for f in grid):
        y[nearest] = 0.
    else:
        y.append(0.)
        y.sort()
    used = [0.]*len(case["wall_normal_speed"])
    rho = case["freestream"]["density"]
    fluxes = []
    for r in records(dst/"prescribed_wall_flux.csv"):
        p = int(r["panel"])
        length, flux = float(r["length"]), float(r["cv_mass_flux"])
        edge = vertices[p+1]-vertices[p]
        start = vertices[p]+edge*used[p]/abs(edge)
        end = start+edge*length/abs(edge)
        for k,faces,lo,hi in ((int(r["cell_i"]),grid[0],start.real,end.real),
                              (int(r["cell_j"]),grid[1],start.imag,end.imag)):
            assert 0 <= k < len(faces)-1
            assert faces[k]-1e-12 <= min(lo,hi) and max(lo,hi) <= faces[k+1]+1e-12
        assert length > 0
        assert abs(flux+length*rho*case["wall_normal_speed"][p]) < 1e-14
        used[p] += length
        fluxes.append(flux)
    assert all(abs(length-abs(b-a))<1e-12 for length,a,b in zip(used,vertices,vertices[1:]))
    assert abs(math.fsum(fluxes)-diag["wall_mass_flux"]) < 1e-12


def run(exe, root, case, vertices, name, speeds, *, replay=None):
    cfg, dst = root/f"{name}.json", root/name
    case = dict(case, case_id=name)
    if speeds is not None:
        case["wall_normal_speed"] = speeds
    if replay is None:
        cfg.write_text(json.dumps(case, indent=2), encoding="utf-8")
        subprocess.run([exe, "--case", cfg, "--out", dst], check=True)
    else:
        saved = replay/cfg.name
        if json.loads(saved.read_text(encoding="utf-8"))!=case:
            raise ValueError(f"Feedback replay diverged at {saved}")
        shutil.copyfile(saved,cfg)
        shutil.copytree(replay/name,dst)
    result = json.loads((dst/"result.json").read_text())
    diag = json.loads((dst/"diagnostics.json").read_text())
    assert result["status"] == "converged"
    if speeds is not None:
        check_ownership(case, vertices, dst, diag)
    residual = result["convergence"]
    assert residual["outer_residual"] <= case["solver"]["nonlinear_tolerance"]
    assert max(residual[k] for k in ("kutta_residual","wake_jump_residual")) < 1e-10
    wake_flux = diag.get("viscous_wake_mass_flux",0.)
    assert abs(diag["wall_mass_flux"]+diag["farfield_mass_flux"]+wake_flux) <= case["solver"]["mass_balance_tolerance"]
    if "displacement" in case["wake"]:
        wake = case["wake"]["displacement"]
        velocities = wake["normal_speed"]
        volume = wake["length_over_c"]*case["reference"]["length"]*math.fsum(velocities)/len(velocities)
        assert abs(wake_flux+case["freestream"]["density"]*volume)<1.e-12
    surface = records(dst/"surface.csv")
    u = case["freestream"]["speed"]
    for i,r in enumerate(surface):
        vn = speeds[i] if speeds is not None else 0.
        assert abs(1-(float(r["tangential_speed"])/u)**2-(vn/u)**2-float(r["cp"])) < 1e-13
    return dict(**result["coefficients"], gamma=diag["circulation"], wall=diag["wall_mass_flux"],
                far=diag["farfield_mass_flux"], **residual), surface


def experiment(exe, root, n, plots):
    case = json.loads(Path(__file__).with_name("case.json").read_text())
    case["freestream"]["density"] = 1.7
    case["solver"]["wall_velocity_fit"] = "tapered_shared_nose"
    vertices = polygon(case)
    bump = prescribed(case, vertices, False)
    step = prescribed(case, vertices, True)
    report, curves = {}, {}
    for placement, shift in (("centered",[0,0]),("shifted",[0.37,-0.23])):
        case["grid"] = {"cells":[n,n], "translation_fraction":shift}
        states = {}
        for tag, speeds in (("base",None), ("zero",[0.]*len(bump)), ("positive",bump),
                            ("negative",[-v for v in bump]), ("net",step)):
            states[tag], surface = run(exe,root,case,vertices,f"{placement}-{tag}",speeds)
            if tag == "base":
                base_surface = surface
            elif tag == "zero":
                assert base_surface == surface and states["zero"] == states["base"]
            elif tag == "positive":
                half = len(bump)//2
                x = [((a+b).real/2-vertices[half].real)/case["reference"]["length"]
                     for a,b in zip(vertices[:half],vertices[1:half+1])]
                curves[placement] = (x,[float(r["cp"])-float(b["cp"]) for r,b in zip(surface[:half],base_surface[:half],strict=True)])
        base, pos, neg, net = (states[k] for k in ("base","positive","negative","net"))
        assert abs(pos["wall"]) < 1e-13 and abs(neg["wall"]) < 1e-13
        expected = 0.0025*case["freestream"]["density"]*case["freestream"]["speed"]*case["reference"]["length"]
        assert abs(net["wall"]+expected) < 1e-13 and net["far"] > 0
        assert abs(pos["gamma"]+neg["gamma"]-2*base["gamma"]) < 2e-6
        assert (pos["lift"]-base["lift"])*(neg["lift"]-base["lift"]) < 0
        report[placement] = states
    (root/"comparison.json").write_text(json.dumps(report,indent=2), encoding="utf-8")
    if plots:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1,2,figsize=(10,4),layout="constrained")
        fig.suptitle(f"Prescribed airfoil transpiration · 5°, {n} × {n} grid")
        x = curves["centered"][0]
        axes[0].plot(x,bump[:len(x)],color="#006e78")
        axes[0].set(xlabel="Upper-surface chord position  $x/c$", ylabel="Prescribed $u_n/U_∞$", title="Balanced blowing and suction")
        for label,(x,cp) in curves.items():
            axes[1].plot(x,cp,label=label.capitalize())
        axes[1].set(xlabel="Upper-surface chord position  $x/c$", ylabel="Change in $C_p$", title="Pressure response relative to zero flux")
        axes[1].legend()
        for ax in axes:
            ax.grid(alpha=0.2)
        fig.savefig(root/"prescribed-airfoil-flux.png",dpi=180)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("--out",type=Path)
    parser.add_argument("--cells",type=int,default=160)
    parser.add_argument("--plots",action="store_true")
    args = parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True)
        experiment(args.executable.resolve(),args.out,args.cells,args.plots)
    elif args.plots:
        parser.error("--plots requires --out")
    else:
        with TemporaryDirectory() as tmp:
            experiment(args.executable.resolve(),Path(tmp),args.cells,False)
