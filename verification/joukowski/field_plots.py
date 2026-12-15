"""Airfoil plots in chord coordinates using the exported native mesh and fields."""
import base64
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.lines import Line2D
import numpy as np
from scipy.interpolate import RegularGridInterpolator


INK,SLATE,TEAL,ORANGE = "#102b40","#486175","#007973","#c34e24"
SPEED = LinearSegmentedColormap.from_list("speed",["#211849","#28438d","#1c7da2","#25b9ad",
                                                  "#a3e2b6","#ffe891","#fc9a4e","#dc402e","#821233"])
PRESSURE = LinearSegmentedColormap.from_list("pressure",["#163775","#226bac","#6fbcdb","#c5e6ec",
                                                        "#f9f9f3","#ffe4b5","#f8a360","#d95337","#881432"])


def header(fig,title,subtitle):
    fig.text(.067,.98,title,fontsize=20,weight="bold",va="top",color=INK)
    fig.text(.067,.932,subtitle,fontsize=10.5,va="top",color=SLATE)


def plot_body(ax,f,color=INK):
    body = (f.body-[f.x0,f.y0])/f.chord
    ax.fill(*body.T,color=color,ec=INK,lw=1.,zorder=6)


def wake_line(f):
    cfg = f.case["wake"]["displacement"]
    if "y_over_c" in cfg:
        x,y = np.loadtxt(f.path/"wake_path.csv",delimiter=",",skiprows=1,usecols=(0,1)).T
        return 1+np.r_[0.,x],np.r_[0.,y]
    count = len(cfg["normal_speed"])+1
    return np.linspace(1,1+cfg["length_over_c"],count),np.zeros(count)


def mesh_panel(ax,f,limits,detail=False):
    x1,x2,y1,y2 = limits
    x,y = (f.xf-f.x0)/f.chord,(f.yf-f.y0)/f.chord
    ax.set(xlim=(x1,x2),ylim=(y1,y2),aspect="equal",xlabel="x / c",ylabel="y / c")
    ax.set_facecolor("#f6fafb")
    rects = [[(x[i],y[j]),(x[i+1],y[j]),(x[i+1],y[j+1]),(x[i],y[j+1])]
             for j,i in zip(*np.where(f.cut))]
    ax.add_collection(PolyCollection(rects,facecolors="#ffbf76",edgecolors="none"))
    lines = [[(a,y1),(a,y2)] for a in x if x1<a<x2]+[[(x1,b),(x2,b)] for b in y if y1<b<y2]
    ax.add_collection(LineCollection(lines,lw=.65 if detail else .33,color="#92acbb",zorder=2))
    if detail:
        X,Y = (f.X-f.x0)/f.chord,(f.Y-f.y0)/f.chord
        visible = (X>=x1)&(X<=x2)&(Y>=y1)&(Y<=y2)&f.valid
        ax.scatter(X[visible],Y[visible],c=TEAL,s=9,lw=0,zorder=4)
    plot_body(ax,f)
    if detail:
        pts = (f.body-[f.x0,f.y0])/f.chord
        ax.scatter(*pts.T,s=6,c="#ffffff",edgecolors=INK,lw=.35,zorder=7)
    ax.plot(*wake_line(f),color=ORANGE,lw=1.8,ls="--",zorder=5)
    ax.tick_params(labelsize=9)


def mesh_figure(f,shifted,path):
    fig = plt.figure(figsize=(12,8.5))
    h = np.diff(f.xf)[0]/f.chord
    header(fig,"Airfoil mesh and cut cells",
           f"Joukowski section    /    {f.nx} × {f.ny} Cartesian cells    /    {len(f.body):,} wall panels    /    Δx/c = {h:.5f}")
    top = fig.add_axes([.085,.553,.88,.32])
    mesh_panel(top,f,(-.105,1.145,-.145,.145))
    for limits in [(-.032,.084,-.034,.034),(.923,1.039,-.034,.034)]:
        a,b,c,d = limits
        top.add_patch(Rectangle((a,c),b-a,d-c,ec=ORANGE,lw=1.5,fill=False,zorder=8))
    a = fig.add_axes([.085,.111,.39,.315])
    b = fig.add_axes([.575,.111,.39,.315])
    mesh_panel(a,f,(-.032,.084,-.034,.034),True)
    mesh_panel(b,shifted,(.923,1.039,-.034,.034),True)
    a.set_title("Leading edge   /   centered grid",loc="left",pad=10)
    b.set_title(f"Trailing edge   /   shifted grid, {shifted.ny} rows",loc="left",pad=10)
    handles = [Rectangle((0,0),1,1,fc=INK,label="Airfoil"),Rectangle((0,0),1,1,fc="#ffbf76",label="Cut cell"),
               Line2D([],[],ls="none",marker="o",ms=5,color=TEAL,label="Velocity sample"),
               Line2D([],[],ls="none",marker="o",ms=5,mfc="white",color=INK,label="Panel vertex"),
               Line2D([],[],ls="--",color=ORANGE,label="Wake line")]
    fig.legend(handles=handles,ncol=5,loc="lower center",bbox_to_anchor=(.51,.006),frameon=False)
    save(fig,path)


def streamlines(f):
    """Integrate dy/dx = v/u in the valid, forward-flowing outer field."""
    x,y = (f.X[0]-f.x0)/f.chord,(f.Y[:,0]-f.y0)/f.chord
    slopes = RegularGridInterpolator((y,x),np.where(f.u>0.05*f.speed,f.v/f.u,np.nan),
                                     bounds_error=False,fill_value=np.nan)
    xs = np.linspace(-.235,1.505,720)
    ys = np.empty((len(xs),29))
    ys[0] = np.linspace(-.35,.31,ys.shape[1])
    dx = xs[1]-xs[0]
    for i,x0 in enumerate(xs[:-1]):
        a = slopes((ys[i],x0))
        ys[i+1] = ys[i]+dx*slopes((ys[i]+.5*dx*a,x0+.5*dx))
    return xs,ys


def draw_lines(ax,f):
    xs,ys = streamlines(f)
    for i,line in enumerate(ys.T):
        ax.plot(xs,line,color="white",alpha=.79,lw=.76,zorder=3)
        for k in (75+45*(i%3),360+45*(i%3),595+45*(i%3)):
            if np.isfinite(line[k+2]):
                ax.annotate("",(xs[k+2],line[k+2]),(xs[k-2],line[k-2]),zorder=3,
                            arrowprops=dict(arrowstyle="-|>",lw=.7,color="white",mutation_scale=8,
                                            shrinkA=0,shrinkB=0))


def surface(f):
    return np.loadtxt(f.path/"surface.csv",delimiter=",",skiprows=1,usecols=(1,2,5)).T


def map_panel(ax,f,field,wall,norm,cmap,levels=None):
    # Interpolate valid cell centers up to the exported wall samples.
    X,Y = (f.X-f.x0)/f.chord,(f.Y-f.y0)/f.chord
    keep = f.valid & (X>-.26)&(X<1.54)&(abs(Y)<.39)
    sx,sy,_ = surface(f)
    xx,yy = np.r_[X[keep],(sx-f.x0)/f.chord],np.r_[Y[keep],(sy-f.y0)/f.chord]
    triangulation = mpl.tri.Triangulation(xx,yy)
    ax.tripcolor(triangulation,np.r_[field[keep],wall],shading="gouraud",norm=norm,cmap=cmap)
    if levels:
        ax.tricontour(triangulation,np.r_[field[keep],wall],levels=levels,colors=INK,
                      linewidths=.6,linestyles="solid",alpha=.35)
    plot_body(ax,f,"#ffffff")
    ax.set(xlim=(-.2,1.5),ylim=(-.32,.32),aspect="equal",ylabel="y / c")
    ax.set_yticks([-.3,-.15,0,.15,.3])
    ax.tick_params(labelsize=9)


def flow_figure(f,path):
    fig = plt.figure(figsize=(12,10.15))
    fs = f.case["freestream"]
    re = f.speed*f.chord*fs["density"]/fs["dynamic_viscosity"]
    header(fig,"Outer flow around the coupled airfoil",
           f"Joukowski    /    α = {fs['angle_of_attack_deg']:g}°    /    Re = {re/1e6:g} million    /    {f.nx} × {f.ny} cells    /    incompressible potential flow")
    u = np.hypot(f.u,f.v)/f.speed
    _,_,cp = surface(f)
    for idx,(title,data,wall,cmap,norm,ticks) in enumerate([
        ("Speed ratio   |V| / U∞",u,np.sqrt(1-cp),SPEED,TwoSlopeNorm(1.,0.,1.3),[0,.5,.8,1,1.1,1.2,1.3]),
        ("Pressure coefficient   Cₚ",f.cp,cp,PRESSURE,TwoSlopeNorm(0.,-.7,1.),[-.6,-.4,-.2,0,.2,.4,.6,.8,1])]):
        y = .503-idx*.415
        ax = fig.add_axes([.075,y,.815,.362])
        map_panel(ax,f,data,wall,norm,cmap,[-.5,-.35,-.2,-.1,0,.1,.2,.4,.6] if idx else None)
        ax.set_title(title,loc="left",pad=8)
        if idx==0:
            draw_lines(ax,f)
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("Distance from leading edge   x / c")
            k = np.argmin(cp)
            sx,sy,_ = surface(f)
            peak = ((sx[k]-f.x0)/f.chord,(sy[k]-f.y0)/f.chord)
            ax.annotate(f"Peak suction   Cₚ = {cp[k]:.3f}\nx/c = {peak[0]:.3f}",peak,(.23,.208),
                        arrowprops=dict(arrowstyle="-|>",color=INK,lw=1.1),zorder=8,
                        bbox=dict(boxstyle="round,pad=.4",fc="white",ec="none",alpha=.94))
        cax = fig.add_axes([.908,y+.008,.013,.346])
        cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax,ticks=ticks)
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=9,length=3)
    fig.text(.075,.019,"White paths follow the computed velocity. The integral boundary layer supplies wall forcing. Its internal velocity profile is unresolved.",
             fontsize=9,color=SLATE)
    save(fig,path)


def coupling_figure(f,base,path):
    fig = plt.figure(figsize=(12,10.5))
    header(fig,"How boundary-layer feedback changes the pressure",
           "Centered grid    /    coupled minus zero feedback    /    same mesh and freestream")
    ax = fig.add_axes([.075,.525,.815,.35])
    x,_,cp = surface(f)
    delta = cp-surface(base)[2]
    norm = mpl.colors.Normalize(-.012,.012)
    map_panel(ax,f,f.cp-base.cp,delta,norm,PRESSURE,[-.008,-.004,0,.004,.008])
    ax.set_title("Pressure change   ΔCₚ",loc="left",pad=8)
    ax.set_xlabel("Distance from leading edge   x / c")
    ax.plot(*wake_line(f),ls="--",lw=1,color=INK)
    bar = fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=PRESSURE),
                       cax=fig.add_axes([.908,.533,.013,.335]),extend="both",
                       ticks=np.arange(-.012,.013,.004))
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=9)
    left = fig.add_axes([.085,.142,.376,.25])
    right = fig.add_axes([.58,.142,.376,.25])
    left.set(title="Surface pressure change",xlabel="Chord position   x / c",ylabel="ΔCₚ")
    right.set(title="Displacement thickness",xlabel="Arc from stagnation point   s / c",ylabel="δ* / c   × 10³")
    with (f.path/"boundary_layer.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    layer = json.loads((f.path/"boundary_layer.json").read_text())
    for side,idx,color in zip(("upper","lower"),np.split(np.arange(len(x)),2),(TEAL,ORANGE)):
        left.plot((x[idx]-f.x0)/f.chord,delta[idx],color=color,lw=1.6,label=side.capitalize())
        branch = [r for r in rows if r["branch"]==side]
        right.plot([float(r["s"])/f.chord for r in branch],
                   [1000*float(r["displacement_thickness"])/f.chord for r in branch],lw=2,color=color)
    left.axhline(0,color=SLATE,lw=.7)
    trip = layer["trip_s_over_c"]
    right.axvline(trip,ls="--",color=SLATE,lw=1.)
    right.text(trip+.025,.91,f"Trip at {trip:g}c",transform=right.get_xaxis_transform(),color=SLATE,fontsize=9)
    for ax in (left,right):
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.23)
        ax.margins(x=.025)
    fig.legend(*left.get_legend_handles_labels(),loc="lower center",bbox_to_anchor=(.5,.041),ncol=2,frameon=False)
    fig.text(.5,.02,"Blue indicates lower pressure with feedback. Red indicates higher pressure. The dashed line follows the viscous wake.",
             fontsize=9,ha="center",color=SLATE)
    save(fig,path)


def wake_figure(fields,path):
    fig,axes = plt.subplots(1,2,figsize=(11.8,5.8))
    fig.subplots_adjust(left=.08,right=.97,bottom=.23,top=.73,wspace=.25)
    aligned = "y_over_c" in fields["centered","coupled"].case["wake"]["displacement"]
    title = "Viscous wake alignment" if aligned else "First estimate of wake deflection"
    note = ("The initial wake is horizontal. The coupled path follows the sampled mean velocity."
            if aligned else "The solver holds the wake straight. Integrating the flow direction along that line gives a trial path.")
    fig.text(.06,.91,title,fontsize=19,weight="bold")
    fig.text(.06,.84,note,fontsize=10.5,color=SLATE)
    for side,mark in (("centered","o"),("shifted","s")):
        for state,label,color in (("inviscid","Zero feedback",SLATE),("coupled","Coupled",TEAL)):
            f = fields[side,state]
            if aligned:
                x,y,u,v = np.loadtxt(f.path/"wake_path.csv",delimiter=",",skiprows=1,usecols=(0,1,2,3)).T
                x,y,slope = np.r_[0.,x],np.r_[0.,y],np.r_[0.,v/u]
            else:
                x,slope,y = np.loadtxt(f.path/"wake_projection.csv",delimiter=",",skiprows=1).T
            style = "-" if side=="centered" else "--"
            axes[0].plot(x,np.degrees(np.arctan(slope)),ls=style,lw=1.8,color=color,
                         label=label+", "+side,marker=mark,ms=4,markevery=4,mfc="white")
            axes[1].plot(x,y*100,ls=style,lw=1.8,color=color,marker=mark,ms=4,markevery=4,mfc="white")
    axes[0].set(title="Local direction along the wake",ylabel="Angle above horizontal (degrees)")
    axes[1].set(title="Viscous wake path" if aligned else "Projected path above the straight wake",
                ylabel="Vertical offset (% chord)")
    for ax in axes:
        ax.set(xlabel="Distance aft of trailing edge / chord",xlim=(-.005,x[-1]+.006),ylim=(0,None))
        ax.axvline(.25,color=ORANGE,ls=":",lw=1.25)
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y",alpha=.23)
    handles,_ = axes[0].get_legend_handles_labels()
    handles.append(Line2D([],[],color=ORANGE,ls=":",label="Drag station"))
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.045),frameon=False,ncol=5,fontsize=9)
    save(fig,path)


def save(fig,path):
    fig.savefig(path,dpi=165,facecolor="white")
    plt.close(fig)


def explorer(f,base,path):
    """Embed the centered grid in one offline HTML file, including its native masks."""
    # The canvas uses a uniform pixel lattice. The shifted mesh has a split row.
    for faces in (f.xf,f.yf):
        np.testing.assert_allclose(np.diff(faces),faces[1]-faces[0],atol=1.e-14,rtol=0)
    def encode(a):
        return base64.b64encode(a.astype("<f4").tobytes()).decode("ascii")
    fs = f.case["freestream"]
    xs,ys = streamlines(f)
    data = dict(nx=f.nx,ny=f.ny,x=(f.xf[0]-f.x0)/f.chord,y=(f.yf[0]-f.y0)/f.chord,
                dx=(f.xf[1]-f.xf[0])/f.chord,dy=(f.yf[1]-f.yf[0])/f.chord,
                angle=fs["angle_of_attack_deg"],re=round(f.speed*f.chord*fs["density"]/fs["dynamic_viscosity"]),
                body=((f.body-[f.x0,f.y0])/f.chord).round(8).tolist(),
                wake=np.column_stack(wake_line(f)).tolist(),
                u=encode(f.u/f.speed),v=encode(f.v/f.speed),cp=encode(f.cp),delta=encode(f.cp-base.cp),
                cut=base64.b64encode(f.cut.astype("uint8").tobytes()).decode("ascii"),
                lines=[np.c_[xs[k],line[k]].round(5).tolist() for line in ys.T
                       for k in [np.flatnonzero(np.isfinite(line))[::3]]],
                palettes=[[mpl.colors.to_hex(cm(t)) for t in np.linspace(0,1,256)] for cm in (SPEED,PRESSURE)])
    template = Path(__file__).with_name("explorer.html").read_text(encoding="utf-8")
    path.write_text(template.replace("/*FIELD_DATA*/",json.dumps(data,separators=(",",":"),allow_nan=False)),
                    encoding="utf-8")


def render(fields,out):
    out.mkdir(exist_ok=True,parents=True)
    f = fields["centered","coupled"]
    with plt.rc_context({"font.size":10,"axes.titlesize":12,"axes.titleweight":"bold","axes.labelcolor":SLATE,
                         "text.color":INK,"axes.edgecolor":"#9aafbb","xtick.color":SLATE,"ytick.color":SLATE}):
        mesh_figure(f,fields["shifted","coupled"],out/"airfoil-mesh.png")
        flow_figure(f,out/"airfoil-flow.png")
        coupling_figure(f,fields["centered","inviscid"],out/"airfoil-feedback.png")
        wake_figure(fields,out/"airfoil-wake.png")
        explorer(f,fields["centered","inviscid"],out/"airfoil-explorer.html")
