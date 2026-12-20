"""Post hoc (added after the Design A draws were seen). Two orbit-level checks tied to what DR3 reported.
(1) Orbit-free: DR4's re-calibrated epochs inside the DR3 time window, 5-parameter fit: is the DR3 excess still there?
(2) Orbits with free tilt and e<=0.6 that also produce the DR3 excess (signal rms 0.15-0.45 mas in the DR3 window after its own 5-parameter fit; DR3 published excess noise 0.307 mas): how many does DR4 allow?"""
import numpy as np,recon,dr4_fit as d
from engine import *
rng=np.random.default_rng(303); y=d.w-d.al(*d.outer(d.t)); st=Star(d.t,d.S,d.C,d.pf,y,d.s,.066); k=d.t<2017.405; B=d.base[k]
def rs(x,j):
    W=1/np.sqrt(d.s[k]**2+j**2); q=np.linalg.lstsq(B*W[:,None],(x.T*W).T,rcond=None)[0]; return x-B@q,W
r,W=rs(y[k],.066); n=k.sum(); print('DR3 window: %d transits %.2f-%.2f; residual rms %.3f mas (dof-corrected %.3f); chi2 with 0.066 jitter %.1f for %d dof'%(n,d.t[k].min(),d.t[k].max(),r.std(),(r@r/(n-5))**.5,((r*W)**2).sum(),n-5))
for x in (.15,.2,.25,.307):
    V=np.sqrt(d.s[k]**2+.066**2+x**2); c=[]
    for _ in range(20000//20): e=rng.normal(0,V); q,_w=rs(e,.066); c.append((q@q/(n-5))**.5)
    c=np.array(c); print('   if an extra %.3f mas (rms, random) were present: expected rms %.3f, 1st percentile %.3f; P(rms <= observed) = %.4f'%(x,c.mean(),np.percentile(c,1),(c<=(r@r/(n-5))**.5).mean()))
N=400000; a,m=recon.draw(N,'A',rng); ms=1.47; a0,P=size(a,m,ms,d.PLX); t=d.t
def sim(lo,hi,emax,cop):
    e=rng.uniform(0,emax,hi-lo); M0=rng.uniform(0,2*np.pi,hi-lo); w=rng.uniform(0,2*np.pi,hi-lo); V=ti(w,np.full(hi-lo,CO),np.full(hi-lo,CI)) if cop else ti(w,rng.uniform(0,2*np.pi,hi-lo),rng.uniform(-1,1,hi-lo)); E=kep(2*np.pi*(t-2017.5)[:,None]/P[lo:hi]+M0,e); X,Y=np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)
    return a0[lo:hi]*(d.C[:,None]*(X*V[:,0]+Y*V[:,2])+d.S[:,None]*(X*V[:,1]+Y*V[:,3])),e
for cop,emax in ((True,.2),(True,.6),(False,.2),(False,.6)):
    D=[];R=[]
    for lo in range(0,N,20000):
        s,e=sim(lo,lo+20000,emax,cop); z=s*st.W[:,None]; z=z-st.Q@(st.Q.T@z); D.append((z*z).sum(0)-2*st.y@z); q,_=rs(s[k],0*1.+.066); R.append(np.sqrt((q*q).sum(0)/(n-5)))
    D=np.concatenate(D);R=np.concatenate(R); u=(R>.15)&(R<.45); g=np.exp(-.5*((R-.307)/.08)**2); L=np.exp(-.5*np.clip(D,-50,700))
    print('%s e<=%.1f: all draws >25 %.2f%%, >100 %.2f%% | draws that reproduce the DR3 excess (%.0f%%): >25 %.3f%%, >100 %.2f%%, lowest penalty %.1f | mean likelihood ratio companion/none: all %.2g, DR3-consistent %.2g'%('coplanar' if cop else 'any tilt',emax,100*(D>25).mean(),100*(D>100).mean(),100*u.mean(),100*(D[u]>25).mean(),100*(D[u]>100).mean(),D[u].min(),L.mean(),L[u].mean()),flush=True)
