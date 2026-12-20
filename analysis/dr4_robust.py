"""Robustness of the DR4 limit: free inclination, injection-recovery, dropping outliers, error inflation, Hill/overlap numbers."""
import numpy as np, dr4_fit as d
rng=np.random.default_rng(3); y=d.w-d.al(*d.outer(d.t)); B=d.base; j=.066
def free(a,yy,j=j,idx=slice(None)):
    ph=2*np.pi*d.t/d.P(a); A=np.c_[B,d.S*np.cos(ph),d.S*np.sin(ph),d.C*np.cos(ph),d.C*np.sin(ph)][idx]; W=1/np.sqrt(d.s[idx]**2+j*j); U=A*W[:,None]; N=np.linalg.inv(U.T@U); p=N@(U.T@(yy[idx]*W)); return p[5:],N[5:,5:],(((yy[idx]-A@p)*W)**2).sum()
semi=lambda p:np.linalg.svd(np.array([[p[0],p[1]],[p[2],p[3]]]),compute_uv=False)[0]
m_of=lambda a0,a:a0/(d.PLX*a)*d.MS/d.MJ
print('free-inclination circular fit: photocentre semi-major axis a0 (mas), equivalent mass, 99.87% upper mass by posterior draws; jitter 0.066 and 2x larger (0.132)')
for a in (1.347,2.0,2.28,2.5,2.72,3.09,3.33):
    o=[]
    for jj in (.066,.132):
        p,N,c=free(a,y,jj); q=rng.multivariate_normal(p,N,20000); o+=[semi(p),m_of(semi(p),a),m_of(np.percentile([semi(z) for z in q],99.87),a)]
    print('  a=%.2f a0=%.3f m=%.2f upper=%.1f | inflated errors: upper=%.1f | signal expected for 10 MJup %.3f mas'%(a,o[0],o[1],o[2],o[5],10*d.MJ/d.MS*d.PLX*a))
print('injection: add Lagrange Model companions (coplanar circular, 200 random phases) to the real residuals, recover mass')
for m,a in ((10.,3.0886),(11.,2.7207),(11.46,2.2781),(14.,3.3255)):
    r=[]; e=[]
    for k in range(200):
        x,v=d.rel(a,0.,0.,rng.uniform(0,2*np.pi),2017.5,d.t,m); yy=y-d.al(x,v)*m*d.MJ/d.MS; p,N,c=free(a,yy); r.append(m_of(semi(p),a)); W=1/np.sqrt(d.s**2+j*j); U=B*W[:,None]; q=np.linalg.lstsq(U,yy*W,rcond=None)[0]; e.append((yy-B@q).std())
    print('  m=%.2f a=%.2f: recovered %.2f +- %.2f; 5-par residual rms would be %.3f-%.3f mas (real data: %.3f)'%(m,a,np.mean(r),np.std(r),min(e),max(e),d.r5.std() if hasattr(d,'r5') else .092))
keep=np.abs(y-B@np.linalg.lstsq(B,y,rcond=None)[0])<.2
print('drop |resid|>0.2 mas:',(~keep).sum(),'transits removed;',[(a,round(m_of(semi(free(a,y,idx=keep)[0]),a),2)) for a in (1.347,2.28,2.72,3.33)])
print('Hill spacing (mutual Hill radii) and Wisdom overlap edges')
def hill(m1,a1,m2,a2): rh=((m1+m2)*d.MJ/(3*d.MS))**(1/3)*(a1+a2)/2; return (a2-a1)/rh
for lab,m1,a1,m2,a2 in (('Lagrange 11.5 MJ@2.28 + JWST 2@6.77',11.46,2.28,2,6.77),('Lagrange 14@3.33 + JWST 7@5.9 (worst)',14,3.33,7,5.9),('DR4 5@1.35 + JWST 2@6.77',5,1.35,2,6.77),('JWST 2@6.77 + e',2,6.77,7.4,16.1),('JWST 2@7.9 + e',2,7.9,7.4,16.1),('JWST 7@7.9 + e',7,7.9,7.4,16.1),('e + d',7.4,16.1,9.2,26.4)): print('  %-42s Delta=%.1f (two-planet Hill-stable if >3.46)'%(lab,hill(m1,a1,m2,a2)))
w=lambda m,a:1.5*a*(m*d.MJ/d.MS)**(2/7)
print('  chaotic zone edges: outside Lagrange 14 MJ@3.33: %.2f au; inside e (7.4 MJ, 16.1 au) circular: %.2f au; measured from e pericentre (13.8): %.2f au'%(3.33+w(14,3.33),16.1-w(7.4,16.1),13.8-w(7.4,16.1)))
