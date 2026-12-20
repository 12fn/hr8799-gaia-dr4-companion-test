"""Coplanar, e<=0.2. limits: largest mass (<=80 MJ) with any orbit found at penalty <=25 (or <=100), every mass step polished. draws: the 2,000 saved mass-distance pairs, with the extra terms."""
import sys,json,numpy as np,dr4_fit as d
from multiprocessing import Pool
from engine import size
from joint import star,PG
import designA_outer as o
ST={(acc,P):star(acc,P) for acc in (False,True) for P in (None,*PG)}; MODELS=dict(five=(False,[None]),drift=(True,[None]),both=(True,list(PG)))
def pen(a,m,ms,model,n=3,stop=None):
    acc,Ps=MODELS[model]; c0=min(ST[acc,P].c0 for P in Ps); a0,Pc=size(a,m,ms,d.PLX); best=1e9
    for P in Ps:
        s=ST[acc,P]; b=s.prof(Pc,a0,.2,True,polish=False)+s.c0-c0
        if b-best<60: b=min(b,s.prof(Pc,a0,.2,True,nstart=n)+s.c0-c0)
        best=min(best,b)
    return best
MG=np.geomspace(80,.5,90)
def lim(j):
    a,model=j; R={}
    for X in (25,100):
        hi=None
        for m in MG:
            if pen(a,m,1.47,model)<=X: break
            hi=m
        else: m=0.
        lo=m
        if hi and lo:
            for _ in range(5): mid=(lo*hi)**.5; lo,hi=(mid,hi) if pen(a,mid,1.47,model)<=X else (lo,mid)
        R[X]=None if hi is None else float(hi)
    return a,model,R
def draw(j):
    k,a,m=j; rng=np.random.default_rng([20261220,77,k]); ms=np.clip(rng.normal(1.47,.12),1.23,1.71); y=d.w-d.al(*o.outer_draw(ms,rng)); out=[]
    for s in ST.values(): s.set(y)
    for model in MODELS: out.append(pen(a,m,ms,model,2))
    return a,m,*out
if __name__=='__main__':
    if sys.argv[1]=='limits':
        A=np.geomspace(1.6,6,34); jobs=[(float(a),q) for q in MODELS for a in A]
        with Pool(8) as p: R=p.map(lim,jobs,chunksize=1)
        json.dump([dict(a=a,model=q,m25=r[25],m100=r[100]) for a,q,r in R],open('limits2.json','w'),indent=0)
        for q in MODELS: print(q,[(round(a,2),r[25] and round(r[25],1),r[100] and round(r[100],1)) for a,w,r in R if w==q][::3])
    else:
        J=json.load(open('designA_draws_1.json'))['A best-coplanar orbit, e<=0.2']
        with Pool(8) as p: R=np.array(p.map(draw,[(k,a,m) for k,(a,m) in enumerate(zip(J['a'],J['m']))],chunksize=8))
        json.dump(R.round(3).tolist(),open('draws2.json','w')); a,m=R[:,0],R[:,1]; box=(a>=2)&(a<=3)&(m>=10)&(m<=15)
        for i,q in enumerate(MODELS): v=R[:,2+i]; print('%-6s all n=%d >25: %d >100: %d min %.1f | box n=%d >25: %d >100: %d min %.1f | survivors beyond 3.3 au: %d of %d'%(q,len(v),(v>25).sum(),(v>100).sum(),v.min(),box.sum(),(v[box]>25).sum(),(v[box]>100).sum(),v[box].min(),((v<=25)&(a>3.3)).sum(),(v<=25).sum()))
