"""Export and check native Joukowski mesh, velocity and pressure samples."""
import argparse
import base64
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import xml.etree.ElementTree as ET

import numpy as np
from scipy.spatial import cKDTree
from scipy.integrate import cumulative_trapezoid

import _aeroflow  # noqa: F401
from aeroflow.airfoil import baseline
from aeroflow.checks import check
from transition_feedback import check_convergence


def load_field(path,case):
    mesh = json.loads((path/"mesh.json").read_text())
    nx,ny = mesh["cells"]
    xf,yf = (np.asarray(mesh[k]) for k in ("x_faces","y_faces"))
    assert (len(xf),len(yf))==(nx+1,ny+1)
    assert np.all(np.diff(xf)>0) and np.all(np.diff(yf)>0)
    raw = np.loadtxt(path/"field.csv",delimiter=",",skiprows=1,
                     converters={k:lambda v:float(v or "nan") for k in range(8,12)})
    i,j,X,Y,active,fluid,west,south,phi,u,v,cp = raw.T.reshape(12,ny,nx)
    np.testing.assert_array_equal(j*nx+i,np.arange(nx*ny).reshape(ny,nx))
    np.testing.assert_allclose(X[0],.5*(xf[1:]+xf[:-1]),atol=1.e-14,rtol=0)
    np.testing.assert_allclose(Y[:,0],.5*(yf[1:]+yf[:-1]),atol=1.e-14,rtol=0)
    active,fluid = active.astype(bool),fluid.astype(bool)
    east = np.c_[west[:,1:],np.ones(ny)]
    north = np.vstack((south[1:],np.ones(nx)))
    assert min(west.min(),south.min())>=0 and max(west.max(),south.max())<=1
    assert np.array_equal(active,np.isfinite(phi))
    valid = active & fluid & (west+east>0) & (south+north>0)
    assert all(np.array_equal(np.isfinite(a),valid) for a in (u,v,cp))
    speed = case["freestream"]["speed"]
    np.testing.assert_allclose(cp,1-(u*u+v*v)/speed**2,atol=1.e-13,rtol=0)
    body = np.asarray(mesh["body_vertices"])
    assert len(body)==case["geometry"]["panels"]
    chord = case["reference"]["length"]
    x0,y0 = body[len(body)//2]
    assert abs(body[0,0]-x0-chord)<1.e-12
    cut = active & (np.minimum.reduce((west,south,east,north))<1.)
    return SimpleNamespace(path=path,case=case,nx=nx,ny=ny,xf=xf,yf=yf,X=X,Y=Y,active=active,
                           west=west,south=south,fluid=fluid,cut=cut,valid=valid,phi=phi,u=u,v=v,
                           cp=cp,speed=speed,x0=x0,y0=y0,chord=chord,body=body)


def check_inviscid(f):
    """Independent complex velocity on the exterior branch of the map."""
    case = f.case
    g = case["geometry"]
    alpha = np.deg2rad(case["freestream"]["angle_of_attack_deg"])
    b,d = g["map_scale"],g["circle_offset"]
    z = (f.X-(f.body[0,0]-2*b))+1j*(f.Y-f.y0)
    distance = cKDTree(f.body).query(np.c_[f.X.ravel(),f.Y.ravel()])[0].reshape(f.X.shape)
    mask = f.valid & (distance>4*max(np.diff(f.xf).max(),np.diff(f.yf).max()))
    q = z[mask]/(2*b)
    root = np.sqrt(q*q-1)
    w = np.where(abs(q+root+d)>abs(q-root+d),q+root+d,q-root+d)
    exact = (np.exp(-1j*alpha)-np.exp(1j*alpha)*((1+d)/w)**2
             +2j*(1+d)*np.sin(alpha)/w)/(1-1/(w-d)**2)
    error = abs((f.u[mask]-1j*f.v[mask])/f.speed-exact)
    rms = np.sqrt(np.mean(error**2))
    print(f.path.name,"exterior velocity RMS / U",rms,"max",error.max())
    check(f"{f.path.name}: exterior velocity RMS error / U", rms, below=.0003)
    check(f"{f.path.name}: exterior velocity peak error / U", error.max(), below=.01)
    return rms


def export(solve,source,dest):
    subprocess.run([solve,"--case",source,"--out",dest,"--field"],check=True)


def paraview(f,base):
    """Write a 2D rectilinear grid, retaining split rows and masked centers."""
    extent = f"0 {f.nx} 0 {f.ny} 0 0"
    root = ET.Element("VTKFile",type="RectilinearGrid",version="1.0",byte_order="LittleEndian")
    grid = ET.SubElement(root,"RectilinearGrid",WholeExtent=extent)
    piece = ET.SubElement(grid,"Piece",Extent=extent)
    def array(parent,name,data,components=1,byte=False):
        raw = np.asarray(data,dtype="u1" if byte else "<f8").tobytes()
        node = ET.SubElement(parent,"DataArray",type="UInt8" if byte else "Float64",Name=name,
                             NumberOfComponents=str(components),format="binary")
        node.text = base64.b64encode(len(raw).to_bytes(4,"little")+raw).decode("ascii")
    cells = ET.SubElement(piece,"CellData",Scalars="Cp",Vectors="Velocity")
    array(cells,"Velocity",np.dstack((f.u,f.v,np.zeros_like(f.u))),3)
    array(cells,"SpeedRatio",np.hypot(f.u,f.v)/f.speed)
    array(cells,"Cp",f.cp)
    array(cells,"DeltaCp",f.cp-base.cp)
    array(cells,"Potential",f.phi)
    array(cells,"CutCell",f.cut,byte=True)
    array(cells,"vtkGhostType",32*(~f.valid),byte=True)
    axes = ET.SubElement(piece,"Coordinates")
    for name,values in zip("XYZ",(f.xf,f.yf,[0.])):
        array(axes,name,values)
    ET.ElementTree(root).write(f.path/"flow.vtr",encoding="utf-8",xml_declaration=True)


def wake_projection(f):
    """First displacement estimate along the current straight sheet, in chords."""
    if "y_over_c" in f.case["wake"]["displacement"]:
        raise ValueError("Use the sampled wake_path.csv for a displaced wake")
    diag = json.loads((f.path/"diagnostics.json").read_text())
    wake = json.loads((f.path/"viscous_wake.json").read_text())["downstream"]["stations"]
    s = np.r_[0.,[p["s"]/f.chord for p in wake]]
    u = np.array([p["edge_speed"] for p in wake])
    assert np.all(u>0)
    # Reconstruct the source jump per column by overlapping wake intervals.
    faces = (f.xf-f.body[0,0])/f.chord
    overlap = np.minimum(faces[1:,None],s[1:])-np.maximum(faces[:-1,None],s[:-1])
    imposed = f.case["wake"]["displacement"]["normal_speed"]
    jump = (np.maximum(0.,overlap)@imposed)/np.diff(faces)
    np.testing.assert_allclose(np.diff(faces)@jump,np.diff(s)@imposed,atol=1.e-14)
    j, = np.flatnonzero(np.isclose(f.yf,f.y0,atol=1.e-12,rtol=0))
    north,south = f.Y[j,0]-f.y0,f.y0-f.Y[j-1,0]
    # Undo the circulation jump. Correct for unequal distances from the
    # seam to recover the mean of the two normal velocities.
    v = (f.phi[j]-f.phi[j-1]-diag["circulation"])/(north+south)
    v += (south/(north+south)-.5)*jump
    x = .5*(faces[1:]+faces[:-1])
    mean_v = np.interp(s[1:],x[x>0],v[x>0])
    # The tangent at the symmetric cusp is horizontal. This is one
    # integration of the original field, with no feedback of the new path.
    slope = np.r_[0.,mean_v/u]
    assert np.isfinite(slope).all()
    return s,slope,cumulative_trapezoid(slope,s,initial=0)


def campaign(root,out,solve):
    if solve:
        out.mkdir(parents=True)
    fields = {}
    for side in ("centered","shifted"):
        history, = root.glob(f"{side}-*-w0/history.json")
        data = json.loads(history.read_text())
        assert data["status"]=="criteria_met" and data["width_cells"]==0
        check_convergence(data)
        for state,row in zip(("inviscid","coupled"),(data["history"][0],data["history"][-1])):
            step = history.parent/f'step-{row["step"]:02d}'
            source = step.with_suffix(".json")
            case = json.loads(source.read_text())
            dest = out/f"{side}-{state}"
            if solve:
                export(solve,source,dest)
            result = json.loads((dest/"result.json").read_text())
            assert result["status"]=="converged"
            assert result["coefficients"]==json.loads((step/"result.json").read_text())["coefficients"]
            f = fields[side,state] = load_field(dest,case)
            print(dest.name,f.nx,f.ny,"active",f.active.sum(),"velocity",f.valid.sum(),
                  "cut",f.cut.sum(),"Cp",np.nanmin(f.cp),np.nanmax(f.cp))
            if "y_over_c" in case["wake"]["displacement"]:
                from downstream_wake import check_alignment
                report = json.loads((dest/"viscous_wake.json").read_text())
                err = check_alignment(case,dest,report)
                assert abs(max(abs(err))-row["path_peak"])<1.e-13
            else:
                s,slope,y = wake_projection(f)
                np.savetxt(dest/"wake_projection.csv",np.column_stack((s,slope,y)),delimiter=",",
                           header="x_aft_over_c,mean_v_over_u,projected_y_over_c",comments="")
                print("Projected offset at",s[-1],"chords",y[-1])
            if state=="inviscid":
                assert "wall_normal_speed" not in case and not any(case["wake"]["displacement"]["normal_speed"])
                check_inviscid(f)
            else:
                base = fields[side,"inviscid"]
                for k in ("xf","yf","body","valid","west","south"):
                    np.testing.assert_array_equal(getattr(base,k),getattr(f,k))
                paraview(f,base)
            (dest/"case.json").write_bytes(source.read_bytes())
    return fields


def check_solver(solve):
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        case = baseline()
        del case["boundary_layer"]
        case["freestream"]["speed"] = 2.5
        for label,shift in (("centered",[0,0]),("shifted",[.37,-.23]),("rotated",[.37,-.23])):
            case["grid"].update(cells=[160]*2,translation_fraction=shift)
            case["wake"]["angle_deg"] = 23 if label=="rotated" else 0
            source = root/(label+".json")
            source.write_text(json.dumps(case))
            export(solve,source,root/label)
            f = load_field(root/label,case)
            assert f.ny==160+(label!="centered") and f.cut.any() and (~f.active).any()
            check_inviscid(f)
            if label=="shifted":
                ref = f
            if label=="rotated":
                for k in ("u","v","cp"):
                    np.testing.assert_allclose(getattr(f,k),getattr(ref,k),rtol=0,atol=2.e-6)
        # A symmetric source along the seam changes the speed but cannot
        # deflect the mean flow at zero incidence on the centered grid.
        case = baseline()
        case["grid"]["cells"] = [160]*2
        case["freestream"]["angle_of_attack_deg"] = 0
        case["boundary_layer"]["transition_length_over_c"] = .01
        case["wake"]["displacement"] = dict(length_over_c=.5,decay_length_over_c=.05,
                                             normal_speed=[-.015]*4+[.002]*12)
        cfg = root/"symmetric.json"
        cfg.write_text(json.dumps(case))
        export(solve,cfg,root/"symmetric")
        field = load_field(root/"symmetric",case)
        _,slope,y = wake_projection(field)
        assert np.max(abs(slope))<1.e-7 and np.max(abs(y))<1.e-7
        np.testing.assert_allclose(field.v,-field.v[::-1],atol=1.e-7,rtol=0)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solve",type=Path)
    parser.add_argument("--campaign",type=Path)
    parser.add_argument("--out",type=Path)
    parser.add_argument("--plots",type=Path)
    args = parser.parse_args()
    if args.campaign and args.out:
        fields = campaign(args.campaign,args.out,args.solve)
        if args.plots:
            from field_plots import render
            render(fields,args.plots)
    elif args.solve and not any((args.campaign,args.out,args.plots)):
        check_solver(args.solve)
    else:
        parser.error("use --solve for regression or --campaign and --out for a paired study")
