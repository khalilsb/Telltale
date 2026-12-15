"""Verify prescribed panel-normal speeds in the native lifting-airfoil solve."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import _aeroflow  # noqa: F401
from aeroflow.airfoil import polygon, run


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
