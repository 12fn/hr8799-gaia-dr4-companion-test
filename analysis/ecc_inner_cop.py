"""Fifth round of PLAN-noise.md: coplanar companion, eccentric inner signal, drift free or tied. Output: strengthen/ecc_inner_cop.json"""
import json,numpy as np,dr4_fit as d,filters_exact as fe,ecc_inner as ei
from multiprocessing import Pool
from scipy.optimize import minimize
from engine import size,ti,FC,VC,ORC,CO,CI
D2=365.25; AT=(2,2.05,2.1,2.3,2.5,2.75,3); MT=(4,5,6,7,8,10,12.5); FREE={}
for c in list(ei.SET):
    b,y,cov=ei.SET[c]; n=len(b.t)-2
    class B2: pass
    q=B2(); q.t,q.S,q.C,q.B=b.t[:n],b.S[:n],b.C[:n],b.B[:n]; FREE[c+' free']=(q,y[:n],cov[:n,:n])
ei.SET.update(FREE); CS=list(ei.SET)
def scan(x):
    c,P,e,M=x; s=ei.star(c,P,e,M); r=[]
    for a in AT:
        for m in MT: a0,Q=size(a,m,1.47,d.PLX); E0,M0,H,g=s.grid(Q,(0,.1,.2)); X=a0*a0*(H@FC.T)-2*a0*(g@VC.T.astype(np.float32)); i,j=np.unravel_index(int(X.argmin()),X.shape); r.append((s.c0+float(X[i,j]),a,m,E0[i],M0[i],ORC[j][0]))
    return x,r
def polish(x):
    c,lim,m,z=x
    def f(p): a=np.clip(p[6],2,3); a0,Q=size(a,m,1.47,d.PLX); s=ei.star(c,*ei.clip(p,lim)); r=s.y-a0*s.cols(Q,min(abs(p[3]),.2),p[4])@ti(p[5],CO,CI); return float(r@r)
    x0=np.array(z,float); st=np.array([6,-.05,.15,-.05,.1,.1,.04 if x0[6]<2.9 else -.04]); 
    for _ in range(2): r=minimize(f,x0,method='Nelder-Mead',options=dict(initial_simplex=np.vstack([x0]+[x0+st*(np.arange(7)==k) for k in range(7)]),maxiter=1200,fatol=5e-3,xatol=1e-4)); x0=r.x
    return x[:3],r.fun
if __name__=='__main__':
    out={}
    with Pool(14) as p:
        K=[(c,l) for c in CS for l in(.5,.95)]; N=dict(zip(K,p.map(ei.null,K,chunksize=1)))
        for c in CS:
            R=p.map(scan,[(c,P,e,M) for P in ei.PI for e in ei.EI for M in ei.MI if e or not M],chunksize=4); J=[]
            for l in(.5,.95):
                for m in MT:
                    L=sorted(((r[0],(x[1]*D2,x[2],x[3],*r[3:],r[1])) for x,rr in R if x[2]<=l for r in rr if r[2]==m),key=lambda q:q[0]); seen={}
                    for q in L:
                        k=(q[1][6],round(q[1][1],1),round(q[1][2]))
                        if k not in seen and len(seen)<8: seen[k]=q
                    J+=[(c,l,m,q[1]) for q in seen.values()]
            Z=p.map(polish,J,chunksize=1)
            for l in(.5,.95): pen=[min(z[1] for z in Z if z[0][1]==l and z[0][2]==m)-N[c,l] for m in MT]; o=out[f'{c} inner e<={l}']=dict(null=round(float(N[c,l]),2),penalty=dict(zip(MT,np.round(pen,1).tolist())),limit=fe.lim(MT,pen)); print(c if 'free' in c else c+' tied','inner e <=',l,json.dumps(o),flush=True)
    json.dump(out,open('strengthen/ecc_inner_cop.json','w'),indent=1)
