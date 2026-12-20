"""Second check of ATTACK.md with our own code. (1) Any tilt allowed: can a 10-15 MJ companion at 2-3 au, e<=0.2, survive? (2) Without the 2016.964 transit, star of 1.71 Msun."""
import json,numpy as np,dr4_fit as d,joint as J
from multiprocessing import Pool
from engine import size
from leave_out import star
N=len(d.t); FULL=np.ones(N,bool); CUT=FULL.copy(); CUT[int(np.argmin(abs(d.t-2016.964)))]=False
MOD=dict(five=[(False,None)],drift=[(True,None)],both=[(True,P) for P in J.PG]); AA=(2,2.02,2.05,2.1,2.2,2.35,2.5,2.65,2.8,2.9,2.95,3); MM=(10,10.5,11.5,12.5,13.5,15)
def tilt(x):
    acc,P,a=x; s=star(FULL,acc,P,.066); r=[]
    for m in MM: a0,Q=size(a,m,1.47,d.PLX); r.append(s.c0+s.prof(Q,a0,.2,False,nstart=4))
    return x,s.c0,r
def heavy(x):
    cut,acc,P,ms=x; s=star(CUT if cut else FULL,acc,P,.066); return x,s.c0,J.boxmin(s,ms)[0]
if __name__=='__main__':
    tj=[(acc,P,a) for v in MOD.values() for acc,P in v for a in AA]; hj=[(c,acc,P,ms) for c in(False,True) for ms in(1.47,1.71) for v in MOD.values() for acc,P in v]
    with Pool(12) as p: H=p.map_async(heavy,hj,chunksize=1); R=p.map(tilt,tj,chunksize=1); H=H.get()
    out=dict(tilt={},coplanar={})
    for k,v in MOD.items():
        Q=[r for r in R if (r[0][0],r[0][1]) in v]; c0=min(r[1] for r in Q); out['tilt'][k]={m:[round(float(x),2) for x in min((r[2][i]-c0,r[0][2]) for r in Q)] for i,m in enumerate(MM)}; print('any tilt',k,'smallest penalty and its a, by mass:',out['tilt'][k])
        for c in(False,True):
            for ms in(1.47,1.71):
                Q=[r for r in H if r[0][0]==c and r[0][3]==ms and (r[0][1],r[0][2]) in v]; D=float(min(r[2] for r in Q)-min(r[1] for r in Q)); out['coplanar'][f'{k} star {ms} '+('without 2016.964' if c else 'all')]=round(D,2); print('coplanar',k,'star',ms,'without 2016.964' if c else 'all transits','penalty',round(D,2),'errors doubled',round(D/4,2))
    json.dump(out,open('tilt_check.json','w'),indent=1)
