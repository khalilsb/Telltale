"""Score rules for the cells of the fit at the nose, on the section at eight places in the grid and four angles, from stored output.

python nose_cells.py FOLDER [128] [64]

FOLDER is the one of drag_parts.py. The numbers are the errors of the force along the chord, times 1e-4. Not part of `aero verify`.
"""
import sys, math, copy, inspect
import numpy as np
from pathlib import Path
import nose
from nose import Pieces, root_coordinates, half_thickness
from swept_nose import Lifting, THICKNESS, real_wall
from drag_parts import focus
src=inspect.getsource(nose.fit).replace('pieces.used.sum(axis=1)','(pieces.used>0).sum(axis=1)')
ns=dict(vars(nose)); exec(src,ns); fit=ns['fit']
F=Path(sys.argv[1]); A=[0,2.6,4,6]
flows=[Lifting(THICKNESS,700,(math.cos(math.radians(a)),math.sin(math.radians(a)))) for a in A]
def inside(x,z): return (x>0)&(x<1)&(np.abs(z)<half_thickness(np.clip(x,0,1),THICKNESS))
for N in map(int,sys.argv[2:]):
    h=1/N; res={}
    for k in range(8):
        P=Pieces(F/f'section-{k}-{N}',h); P.only(P.at[:,0]<1.01); x=P.at[:,0]; ar=P.normal[:,0]*P.size*h*1e4
        pl=P.at[:,None]+h*P.place; X,Z=pl[...,0],pl[...,2]
        # Distance of the centre of the cell from the wall, in cells, below 0 inside the wing.
        s=np.linspace(-.72,.72,6001); wx,wz=s*s,np.sign(s)*half_thickness(np.minimum(s*s,1),THICKNESS)
        near=P.used&(X<.52)&(X>-3*h); u,b=np.unique(np.round(np.stack([X[near],Z[near]],1),9),axis=0,return_inverse=True); b=b.ravel()
        d=np.array([np.hypot(wx-p,wz-q).min() for p,q in u])/h*np.where(inside(u[:,0],u[:,1]),-1,1)
        dist=np.full(X.shape,9.); dist[near]=d[b]
        g=(np.arange(40)+.5)/40-.5; gx,gz=[m.ravel() for m in np.meshgrid(g,g)]     # middle of the open part
        c=np.zeros_like(u)
        for i,(p,q) in enumerate(u):
            if abs(d[i])<.75:
                o=~inside(p+h*gx,q+h*gz)
                if o.any(): c[i]=gx[o].mean(),gz[o].mean()
        move=np.zeros(P.place.shape); move[...,0][near]=c[b,0]; move[...,2][near]=c[b,1]
        far,on=real_wall(P.at,P.normal,0.,h)
        def real(shift,weight):
            R=copy.copy(P); R.at=P.at+far[:,None]*P.normal; R.place=P.place-(far/h)[:,None,None]*P.normal[:,None]+shift; R.used=P.used*weight; return R
        q=np.clip((x-.3)/.2,0,1); share=np.where(on,1-q*q*(3-2*q),0)[:,None]; one=np.ones_like(dist)
        for j,(a,f) in enumerate(zip(A,flows)):
            # The two stored streams are without the sheet; the third flow, at 2.6 degrees, has it.
            r=math.radians(a); r0=math.radians(2.6); mix=lambda m:m(0)*math.cos(r)+math.sin(r)/math.sin(r0)*(m(2)-m(0)*math.cos(r0)); v=mix(lambda i:P.value[...,i])
            if k==0 and a==2.6: print(N,'now, at 2.6, as the program:',(1-(P.found[:,:,2]**2).sum(1))@ar+2e4*f.strength*math.sin(r))
            kn=mix(lambda i:P.known[:,:,i]); old=fit(P,v,kn)[0]
            exact=-2e4*f.strength*math.sin(r)
            for name,sh,w in (('all cells (now)',0,one),('centre outside',0,1.*(dist>0)),('ramp 0 to 1',0,np.clip(dist,0,1)),('ramp -.5 to .5',0,np.clip(dist+.5,0,1)),('all, at middle of open part',move,one)):
                R=real(sh,w); n=fit(R,v,kn,root_coordinates(R,focus))[0]; sp=((share*n+(1-share)*old)**2).sum(1)
                res.setdefault(name,np.zeros((len(A),8)))[j,k]=((1-sp)*ar).sum()-exact
    print(f'{N} cells: mean error (spread over 8 places) at',A,'degrees')
    for name,e in res.items(): print(f'  {name:30s}',' '.join(f'{m:7.2f} ({s:5.2f})' for m,s in zip(e.mean(1),np.ptp(e,axis=1))),flush=True)
