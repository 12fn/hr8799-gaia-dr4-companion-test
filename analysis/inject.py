"""1,000 injections drawn from reconstruction A (e uniform 0-0.2 as published; repeated with 0-0.6), random orientation. Blind search over P, e, phase with free amplitude; a0 recovered 'within 2 sigma' uses the fit's own error.
Primary set (fixed before running): real HR 8799 residuals. Second set: pure Gaussian noise with the fitted errors."""
import numpy as np,time,json,recon,dr4_fit as d
from engine import *
from scipy.optimize import least_squares
rng=np.random.default_rng(77); y=d.w-d.al(*d.outer(d.t)); st=Star(d.t,d.S,d.C,d.pf,y,d.s,.066); sig=1/st.W
ES=np.array([0,.1,.2,.35,.5]); F=np.r_[np.arange(.3,8.0,.03),np.geomspace(1/20,.3,25)[:-1]]; G=[]; KEY=[]
for q in F:
    E,M=[g.ravel() for g in np.meshgrid(ES,MG[::2],indexing='ij')]
    for e,m0 in zip(E,M): G.append(np.linalg.qr(st.cols(1/q,e,m0))[0].astype(np.float32)); KEY.append((q,e,m0))
G=np.concatenate(G,1).T; KEY=np.array(KEY)
def a0of(c): u=(c@c)/2; v=c[0]*c[3]-c[1]*c[2]; return np.sqrt(u+np.sqrt(max(u*u-v*v,0)))
def fit(w):
    yy=st.z(w); g=(G@yy.astype(np.float32)).reshape(-1,4); s=(g*g).sum(1); best=None
    for k in np.argsort(-s)[:200:40]:
        q,e,m0=KEY[k]; Z=st.cols(1/q,e,m0); c=np.linalg.lstsq(Z,yy,rcond=None)[0]
        r=least_squares(lambda p:yy-st.cols(1/p[0],np.clip(p[1],0,.95),p[2])@p[3:],np.r_[q,e+.01,m0,c],bounds=([.02,0,-9]+[-1e4]*4,[9,.97,16]+[1e4]*4),x_scale=[.02,.1,.3,.1,.1,.1,.1],max_nfev=60)
        if best is None or r.cost<best.cost: best=r
    J=best.jac; N=np.linalg.pinv(J.T@J); c=best.x[3:]; h=np.array([(a0of(c+1e-5*np.eye(4)[i])-a0of(c))/1e-5 for i in range(4)]); return best.x,a0of(c),float((h@N[3:,3:]@h)**.5),float(yy@yy-2*best.cost)
def batch(base,emax,n):
    a,m=recon.draw(n,'A',rng); R=[]
    for k in range(n):
        a0,P=size(a[k],m[k],1.47,d.PLX); e=rng.uniform(0,emax); m0=rng.uniform(0,2*np.pi); V=ti(rng.uniform(0,2*np.pi),rng.uniform(0,2*np.pi),rng.uniform(-1,1))*a0; En=kep(2*np.pi*(d.t-2017.5)/P+m0,e); X,Y=np.cos(En)-e,np.sqrt(1-e*e)*np.sin(En)
        w=(y if base=='real' else rng.normal(0,sig))+np.c_[d.C*X,d.S*X,d.C*Y,d.S*Y]@V; x,ar,er,dc=fit(w); R.append((a[k],m[k],P,a0,e,1/x[0],ar,er,dc))
    return np.array(R)
t0=time.time(); out={}
for base,emax in (('real',.2),('gauss',.2),('real',.6)):
    R=batch(base,emax,1000); out[f'{base}_{emax}']=R.tolist(); json.dump(out,open('inject.json','w')); pull=abs(R[:,6]-R[:,3])/R[:,7]; det=R[:,8]>25; short=R[:,2]<5.2; pk=abs(R[:,5]/R[:,2]-1)<.1
    print('%s residuals, e<=%.1f: detected (>25) %.1f%% ; a0 within 2 sigma %.1f%% (P<5.2 yr: %.1f%%) ; within 20%% of truth %.1f%% ; period within 10%%: %.1f%% (P<5.2 yr %.1f%%) [%.0f s]'%(base,emax,100*det.mean(),100*(pull<2).mean(),100*(pull[short]<2).mean(),100*(abs(R[:,6]/R[:,3]-1)<.2).mean(),100*pk.mean(),100*pk[short].mean(),time.time()-t0),flush=True)
