"""Mass above which every orbit is penalised by more than X, against distance, for the figure."""
import numpy as np,json,dr4_fit as d
from engine import *
y=d.w-d.al(*d.outer(d.t)); st=Star(d.t,d.S,d.C,d.pf,y,d.s,.066); A=np.geomspace(.32,8,90); out=dict(a=A.tolist())
for nm,cop,emax,X in (('cop25',True,.2,25),('cop100',True,.2,100),('any25',False,.6,25)):
    L=[]
    for a in A:
        def pen(m): a0,P=size(a,m,1.47,d.PLX); return st.prof(P,a0,emax,cop,polish=False)-X
        g=np.geomspace(.5,400,36); v=np.array([pen(m) for m in g]); k=np.flatnonzero(v<0); k=k[-1] if len(k) else 0
        if k==len(g)-1: L.append(None); continue
        lo,hi=g[k],g[k+1]
        for _ in range(7): mid=(lo*hi)**.5; lo,hi=(mid,hi) if pen(mid)<0 else (lo,mid)
        L.append(float((lo*hi)**.5))
    out[nm]=L; print(nm,[(round(float(a),2),None if x is None else round(x,1)) for a,x in zip(A,L)][::6],flush=True)
json.dump(out,open('limits.json','w'))
