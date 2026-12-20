"""After the referee report (2026-12-20): the published companion tested directly, with Gaia's own 471-day signal and drift allowed for.
Penalty = best chi2 with a dark companion in the box minus best chi2 without it; the same extra terms are fitted in both cases.
Extra terms: a free acceleration (2 columns) and/or a circular orbit of free size and orientation (4 columns), its period free within 471 +- 36 days."""
import sys,json,numpy as np,dr4_fit as d
from multiprocessing import Pool
from scipy.optimize import minimize
from engine import Star,kep,ti,CO,CI,size
T=d.t-2017.5; ACC=np.c_[d.S*T**2/2,d.C*T**2/2]; PG=np.arange(435,508,6)/365.25
y=d.w-d.al(*d.outer(d.t))
def circ(P): ph=2*np.pi*T/P; return np.c_[d.S*np.cos(ph),d.S*np.sin(ph),d.C*np.cos(ph),d.C*np.sin(ph)]
def star(acc,P,jit=.066):
    s=Star(d.t,d.S,d.C,d.pf,y,d.s,jit); B=s.B
    if acc: B=np.c_[B,ACC]
    if P: B=np.c_[B,circ(P)]
    s.B=B; s.Q,_=np.linalg.qr(B*s.W[:,None]); s.set(y); return s
def boxmin(st,ms=1.47,A=(2,3),M=(10,15),emax=.2):
    "lowest chi2 found in the box, all phases and periastra, coplanar"
    R=[]
    for a in np.linspace(*A,21):
        for m in np.linspace(*M,3): a0,P=size(a,m,ms,d.PLX); b=st.prof(P,a0,emax,True,polish=False,full=True); R.append((b[0],a,m,b[1],b[2],b[3]))
    R.sort(); best=R[0]
    def f(p):
        a=np.clip(p[0],*A); m=np.clip(p[1]*10,*M); e=np.clip(abs(p[2]),0,emax); a0,P=size(a,m,ms,d.PLX); r=st.y-a0*st.cols(P,e,p[3])@ti(p[4],CO,CI); return float(r@r)-st.c0
    for r in R[:12]:
        x0=np.array([r[1],r[2]/10,r[3],r[4],r[5]]); sx=np.vstack([x0]+[x0+np.array([.05,.03,.05,.15,.15])*(np.arange(5)==k) for k in range(5)])
        o=minimize(f,x0,method='Nelder-Mead',options=dict(initial_simplex=sx,maxiter=1500,xatol=1e-4,fatol=1e-3))
        if o.fun<best[0]: best=(o.fun,np.clip(o.x[0],*A),np.clip(o.x[1]*10,*M),np.clip(abs(o.x[2]),0,emax),o.x[3],o.x[4])
    return best[0]+st.c0,tuple(float(v) for v in best[1:])
def job(a): acc,P,ms=a; s=star(acc,P); return a,s.c0,*boxmin(s,ms)
if __name__=='__main__':
    # referee's counterexample to the free-tilt curve at 4.024 au
    s=star(False,None); a0,P=size(4.023957,24.467,1.47,d.PLX); r=s.y-a0*s.cols(P,.6,3.267715+2*np.pi*(2017.5-2017.5)/P)@ti(1.643174+np.pi,.593137,.094017); print('referee 4.024 au orbit: %.2f (or %.2f)'%(r@r-s.c0,(lambda q:q@q-s.c0)(s.y-a0*s.cols(P,.6,3.267715)@ti(1.643174,.593137,.094017))),'; our refined minimum there %.2f'%s.prof(P,a0,.6,False,nstart=8),flush=True)
    jobs=[(acc,P,ms) for ms in (1.47,1.71) for acc in (False,True) for P in (None,*PG)]
    with Pool(6) as p: R=p.map(job,jobs,chunksize=1)
    out=[]
    for ms in (1.47,1.71):
        for acc in (False,True):
            for g in (False,True):
                Q=[r for r in R if r[0][2]==ms and r[0][0]==acc and (r[0][1] is not None)==g]; c0=min(Q,key=lambda r:r[1]); c1=min(Q,key=lambda r:r[2]); D=c1[2]-c0[1]
                out.append(dict(ms=ms,acceleration=acc,gaia_signal=g,chi2_without=c0[1],period_without=c0[0][1] and c0[0][1]*365.25,penalty=D,doubled=D/4,a=c1[3][0],m=c1[3][1],e=c1[3][2],period_with=c1[0][1] and c1[0][1]*365.25)); print(json.dumps({k:round(v,2) if isinstance(v,float) else v for k,v in out[-1].items()}),flush=True)
    json.dump(out,open('joint.json','w'),indent=1)
