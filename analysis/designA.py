import sys,numpy as np,time,json,recon,dr4_fit as d
JOB=sys.argv[1]
from engine import *
t0=time.time(); rng=np.random.default_rng([20261220,ord(JOB)]); JIT=.066
y=d.w-d.al(*d.outer(d.t)); st=Star(d.t,d.S,d.C,d.pf,y,d.s,JIT); print('no companion: chi2 %.1f for %d transits, 5 parameters'%(st.c0,len(d.t)))
SM=dict(e=.6,d=.5,c=.6,b=.8)
def outer_draw(ms):
    X=Y=0
    for k,(m,a,e,w,M) in d.OUT.items():
        m2=max(.5,rng.normal(m,SM[k])); x,v=d.rel(a,e,np.radians(w),np.radians(M),2016.0,d.t,m); q=m2*MJ/ms; X=X-q*x; Y=Y-q*v
    return X,Y
def run(variant,n,kind,emax):
    a,m=recon.draw(n,variant,rng); R=np.empty(n)
    for k in range(n):
        ms=np.clip(rng.normal(1.47,.12),1.23,1.71); st.set(d.w-d.al(*outer_draw(ms))); a0,P=size(a[k],m[k],ms,d.PLX)
        if kind=='random': v=ti(rng.uniform(0,2*np.pi),rng.uniform(0,2*np.pi),rng.uniform(-1,1)); r=st.y-a0*st.cols(P,rng.uniform(0,emax),rng.uniform(0,2*np.pi))@v; R[k]=r@r-st.c0
        elif kind=='random-coplanar': v=ti(rng.uniform(0,2*np.pi),CO,CI); r=st.y-a0*st.cols(P,rng.uniform(0,emax),rng.uniform(0,2*np.pi))@v; R[k]=r@r-st.c0
        else: R[k]=st.prof(P,a0,emax,kind=='best-coplanar',nstart=2)
    return a,m,R
out={}
def rep(lab,a,m,R):
    main=a>1.15; print('%-46s n=%d | >25: %.2f%%  >100 (errors doubled): %.2f%% | min %.0f, 1st pct %.0f, median %.0f | 2-3 au mode only: %.2f%% / %.2f%% | worst at a=%.2f m=%.1f  [%.0f s]'%(lab,len(R),100*(R>25).mean(),100*(R>100).mean(),R.min(),np.percentile(R,1),np.median(R),100*(R[main]>25).mean(),100*(R[main]>100).mean(),a[R.argmin()],m[R.argmin()],time.time()-t0),flush=True); out[lab]=dict(a=a.tolist(),m=m.tolist(),R=R.tolist()); json.dump(out,open(f'designA_draws_{JOB}.json','w'))
if JOB=='1':
    for kind,emax in (('random',.6),('random-coplanar',.6)): rep('A '+kind+' orbit, e<=%.1f'%emax,*run('A',2000,kind,emax))
    for emax in (.2,.6): rep('A best-coplanar orbit, e<=%.1f'%emax,*run('A',2000,'best-coplanar',emax))
if JOB=='2': rep('A best orbit, e<=0.6',*run('A',2000,'best',.6))
if JOB=='3':
    rep('A best orbit, e<=0.2',*run('A',2000,'best',.2))
    for v in 'BCD': rep(v+' best orbit, e<=0.6',*run(v,1000,'best',.6))
