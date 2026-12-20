"""Point 3, finished: e grid to 0.98 with finer phase sampling; minimum penalty as a function of e (so the reader sees whether the best orbit is inside the grid)."""
import numpy as np,json,engine,dr4_fit as d
engine.MG=np.arange(120)*2*np.pi/120
from engine import *
y=d.w-d.al(*d.outer(d.t)); st=Star(d.t,d.S,d.C,d.pf,y,d.s,.066); out={}
for cop in (True,False):
    for m in (7.,10.,11.46,14.):
        for lo,hi in ((2.,3.3),(3.3,6.5),(.3,12.)):
            A=np.geomspace(lo,hi,26 if hi<12 else 110); row=[]
            for e in (0,.1,.2,.4,.6,.8,.9,.95,.98):
                b=(1e9,0)
                for a in A:
                    a0,P=size(a,m,1.47,d.PLX); engine.EG=np.array([e]); E,M,H,g=st.grid(P,[e]); V,F=(VC,FC) if cop else (VF,FF); x=float((a0*a0*(H@F.T)-2*a0*(g@V.T.astype(np.float32))).min()); b=min(b,(x,a))
                row.append((e,round(b[0],1),round(float(b[1]),2)))
            out[f'{cop}_{m}_{lo}']=row; print('coplanar' if cop else 'any tilt','m=%.2f a=%.1f-%.1f | '%(m,lo,hi)+'  '.join('e%.2f:%+.0f@%.2f'%r for r in row),flush=True)
json.dump(out,open('edges2.json','w'))
