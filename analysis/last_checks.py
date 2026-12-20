"""Last numbers for the revised note, with our own code: mass limits at 2-3 au without the 2016.964 transit, the any-tilt limit, and a cubic drift."""
import json,numpy as np,dr4_fit as d,joint as J
from multiprocessing import Pool
from engine import size
from leave_out import star
from tilt_check import FULL,CUT,MOD
C3=np.c_[d.S*J.T**3/6,d.C*J.T**3/6]; AA=(2,2.02,2.05,2.1,2.2,2.35,2.5,2.65,2.8,2.9,2.95,3); MM=np.arange(3,16.01,.5)
def mk(case,acc,P):
    s=star(CUT if case=='cut' else FULL,acc,P,.066)
    if case=='cubic': s.B=np.c_[s.B,C3]; s.Q,_=np.linalg.qr(s.B*s.W[:,None]); s.set(J.y)
    return s
def job(x):
    case,k,acc,P,a=x; s=mk(case,acc,P); r=[]
    for m in MM: a0,Q=size(a,m,1.47,d.PLX); r.append(s.c0+s.prof(Q,a0,.2,case!='tilt',nstart=4))
    return case,k,a,s.c0,r
if __name__=='__main__':
    jobs=[(c,k,acc,P,a) for c in('all','cut','tilt','cubic') for k,v in MOD.items() if not(c=='cubic' and k!='both') for acc,P in v for a in AA]
    with Pool(12) as p: R=p.map(job,jobs,chunksize=1)
    out={}
    for c in('all','cut','tilt','cubic'):
        for k in MOD:
            Q=[r for r in R if r[0]==c and r[1]==k]
            if not Q: continue
            c0=min(r[3] for r in Q); best=0
            for a in AA:
                v=np.min([r[4] for r in Q if r[2]==a],0)-c0; i=np.where(v<=25)[0]
                if len(i) and i[-1]+1<len(MM): j=i[-1]; best=max(best,float(MM[j]+(25-v[j])/(v[j+1]-v[j])*.5))
                elif len(i): best=max(best,99.)
            box=min(float(np.min([r[4][n] for r in Q])-c0) for n in range(len(MM)) if MM[n]>=10); out[c+' '+k]=(round(best,2),round(box,2)); print(c,k,'largest mass with penalty<=25:',round(best,2),'| smallest 10-15+ MJ penalty',round(box,2))
    json.dump(out,open('last_checks.json','w'),indent=1)
