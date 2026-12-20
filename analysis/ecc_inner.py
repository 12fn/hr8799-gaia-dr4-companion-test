"""Fourth round of PLAN-noise.md. Output: strengthen/ecc_inner.json"""
import json,sys,numpy as np,dr4_fit as d,filters_exact as fe,flag_robust as fr,hip_joint as hj
from multiprocessing import Pool
from scipy.optimize import minimize
from engine import size,kep,ti,FF,VF,OR
from ecc_corr import CStar,JIT
D2=365.25; PI=np.linspace(435,507,9)/D2; EI=(0,.3,.5,.7,.85,.95); MI=np.arange(24)*2*np.pi/24; AT=(2,2.05,2.1,2.5,3); MT=(7,8,10,12.5,15); CASES=dict(A=('A',0),O=('O',0),A60=('A',60))
def setup(c):
    v,tau=CASES[c]; b=hj.star(v,True,None,.039); n=len(b.t)-2; q=fr.DATA[v]; W=1/q['s']; A=np.c_[q['S'],q['C'],q['S']*q['T'],q['C']*q['T'],q['pf']]; p=np.linalg.lstsq(A*W[:,None],q['y']*W,rcond=None)[0]
    y=np.r_[q['y'],p[2]-hj.LEFT[0],p[3]-hj.LEFT[1]]; w=1/b.W**2; cov=np.diag(w)
    if tau: e2=np.maximum(w[:n]-JIT**2,1e-8); cov[:n,:n]=np.diag(e2)+JIT**2*np.exp(-np.abs(b.t[:n,None]-b.t[None,:n])*D2/tau)
    return b,y,cov
SET={c:setup(c) for c in CASES}
def inner(b,P,e,M): E=kep(2*np.pi*(b.t-2017.5)/P+M,e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); return np.c_[b.S*X,b.S*Y,b.C*X,b.C*Y]
def star(c,P,e,M): b,y,cov=SET[c]; return CStar(b.t,b.S,b.C,None,y,cov,np.c_[b.B,inner(b,P,e,M)])
clip=lambda p,ei:(np.clip(p[0],435,507)/D2,np.clip(abs(p[1]),0,ei),p[2])
def null(x):
    c,ei=x; G=sorted((star(c,P,e,M).c0,P*D2,e,M) for P in PI for e in EI if e<=ei for M in MI)[:6]; best=G[0][0]
    for g in G:
        x0=np.array(g[1:]); r=minimize(lambda p:star(c,*clip(p,ei)).c0,x0,method='Nelder-Mead',options=dict(initial_simplex=np.vstack([x0]+[x0+np.array([6,-.05,.15])*(np.arange(3)==k) for k in range(3)]),maxiter=600,fatol=1e-3)); best=min(best,r.fun)
    return best
def scan(x):
    c,P,e,M=x; s=star(c,P,e,M); r=[]
    for a in AT:
        for m in MT:
            a0,Q=size(a,m,1.47,d.PLX); E0,M0,H,g=s.grid(Q,(0,.1,.2,.4,.6)); X=a0*a0*(H@FF.T)-2*a0*(g@VF.T.astype(np.float32))
            for em in(.2,.6): z=np.where(E0[:,None]<=em+1e-9,X,np.inf); i,j=np.unravel_index(int(z.argmin()),z.shape); r.append((s.c0+float(z[i,j]),em,a,m,E0[i],M0[i],*OR[j]))
    return x,r
def polish(x):
    c,ei,em,a,m,z=x; a0,Q=size(a,m,1.47,d.PLX)
    def f(p): s=star(c,*clip(p,ei)); r=s.y-a0*s.cols(Q,min(abs(p[3]),em),p[4])@ti(p[5],p[6],np.clip(p[7],-1,1)); return float(r@r)
    x0=np.array(z,float); st=np.array([6,-.05,.15,-.05,.1,.1,.1,.1 if x0[7]<.8 else -.1]); best=(1e9,x0)
    for _ in range(2): r=minimize(f,x0,method='Nelder-Mead',options=dict(initial_simplex=np.vstack([x0]+[x0+st*(np.arange(8)==k) for k in range(8)]),maxiter=1500,fatol=5e-3,xatol=1e-4)); x0=r.x
    return x[:5],r.fun
if __name__=='__main__':
    out={}
    with Pool(12) as p:
        N=dict(zip([(c,ei) for c in CASES for ei in(.5,.95)],p.map(null,[(c,ei) for c in CASES for ei in(.5,.95)],chunksize=1))); print('best chi2 without companion',{f'{k}':round(v,2) for k,v in N.items()},flush=True)
        for c in CASES:
            R=p.map(scan,[(c,P,e,M) for P in PI for e in EI for M in MI if e or not M],chunksize=4); J=[]
            for ei in(.5,.95):
                for em in(.2,.6):
                    for m in MT:
                        L=sorted(((r[0],(x[1]*D2,x[2],x[3],*r[4:]),r[2]) for x,rr in R if x[2]<=ei for r in rr if r[1]==em and r[3]==m),key=lambda q:q[0]); seen={}
                        for q in L:
                            k=(q[2],round(q[1][1],1),round(q[1][2]))
                            if k not in seen and len(seen)<10: seen[k]=q
                        J+=[(c,ei,em,q[2],m,q[1]) for q in seen.values()]
            Z=p.map(polish,J,chunksize=1)
            for ei in(.5,.95):
                for em in(.2,.6):
                    pen=[min(z[1] for z in Z if z[0][1]==ei and z[0][2]==em and z[0][4]==m)-N[c,ei] for m in MT]; o=out[f'{c} inner e<={ei} companion e<={em}']=dict(penalty=dict(zip(MT,np.round(pen,1).tolist())),limit=fe.lim(MT,pen)); print(c,'inner e <=',ei,'| companion e <=',em,json.dumps(o),flush=True)
            if fr.__dict__.get('x'): pass
    json.dump(out,open('strengthen/ecc_inner.json','w'),indent=1)
