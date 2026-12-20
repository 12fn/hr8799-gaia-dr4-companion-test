"""Point 3: for fixed masses, the orbit that hides best, with the search widened to a=0.3-12 au and e<=0.9. Free orientation, and coplanar."""
import numpy as np,json,time,dr4_fit as d
from engine import *
y=d.w-d.al(*d.outer(d.t)); st=Star(d.t,d.S,d.C,d.pf,y,d.s,.066); f=np.r_[np.arange(.3,7.6,.012),np.geomspace(1/36,.3,60)[:-1]]; f=np.sort(f); out={}; t0=time.time()
for cop in (True,False):
    for m in (5.,10.,11.46,14.):
        r=[]
        for q in f:
            a=((1.47+m*MJ)/q**2)**(1/3); 
            if not .3<=a<=12: continue
            a0,P=size(a,m,1.47,d.PLX); r.append((a,)+tuple(float(x) for x in st.prof(P,a0,.9,cop,nstart=1,full=True)))
        r=np.array(r); out[f'{m}_{cop}']=r.tolist(); json.dump(out,open('edges.json','w')); k=r[:,1].argmin(); z=(r[:,0]>=2)&(r[:,0]<=3.3); kz=np.flatnonzero(z)[r[z,1].argmin()]
        ok=r[r[:,1]<25,0]; ok2=r[r[:,1]<100,0]
        print('%s m=%.2f: best anywhere %.1f at a=%.2f e=%.2f | within 2.0-3.3 au: %.1f at a=%.2f e=%.2f | NOT excluded (penalty<25) a: %s | (<100): %s [%.0f s]'%('coplanar' if cop else 'any tilt',m,r[k,1],r[k,0],r[k,2],r[kz,1],r[kz,0],r[kz,2],'none' if len(ok)==0 else '%.2f-%.2f (%d pts)'%(ok.min(),ok.max(),len(ok)),'none' if len(ok2)==0 else '%.2f-%.2f (%d pts)'%(ok2.min(),ok2.max(),len(ok2)),time.time()-t0),flush=True)
