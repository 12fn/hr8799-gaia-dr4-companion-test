"""Hipparcos-Gaia proper-motion anomaly with DR4. Long-baseline motion = (DR4 position 2017.5 - Hipparcos-2 position 1991.25)/26.25 yr; compared with DR3-based values and with what planets b-e predict."""
import numpy as np,dr4_fit as d
rng=np.random.default_rng(5); H=(346.86936488243015,21.13437210649572,.60,.45); G4=(346.8702131478031,21.134009835845166,.0112,.0110); G3=(346.87016480276117,21.134030591019936,.037,.040)
def hg(g,ep): dt=ep-1991.25; return (g[0]-H[0])*3.6e6*np.cos(np.radians((g[1]+H[1])/2))/dt,(g[1]-H[1])*3.6e6/dt,np.hypot(H[2],g[2])/dt,np.hypot(H[3],g[3])/dt
L3,L4=hg(G3,2016.),hg(G4,2017.5); print('long-baseline motion: DR3 %.3f %.3f | DR4 %.3f %.3f (+-%.3f, %.3f) | Kervella+2022 108.527 -49.676'%(L3[0],L3[1],*L4))
sets={'DR3':((108.2836,.0563,-50.0402,.0591),L3),'DR4 5-parameter':((108.2440,.0061,-49.9697,.0057),L4),'DR4 with its 471-d orbit':((108.2482,.0067,-49.9583,.0078),L4)}
hw=np.linspace(1989.85,1993.2,60)
def outer(tt,q,ms):
    X=Y=0
    for k,(m,a,e,w,M) in d.OUT.items(): x,v=d.rel(a,e,np.radians(w),np.radians(M),2016.0,tt,m); X=X-q[k]*d.MJ/ms*x; Y=Y-q[k]*d.MJ/ms*v
    return X,Y
def pred(tmask,ref,q,ms):
    j=.066; W=1/np.sqrt(d.s[tmask]**2+j*j); X,Y=outer(d.t[tmask],q,ms); s=X*d.S[tmask]+Y*d.C[tmask]; T=d.t[tmask]-ref; B=np.c_[d.S[tmask],d.C[tmask],d.S[tmask]*T,d.C[tmask]*T,d.pf[tmask]]; p=np.linalg.lstsq(B*W[:,None],s*W,rcond=None)[0]; hx,hy=outer(hw,q,ms); x0,y0=np.polyfit(hw-1991.25,hx,1)[1],np.polyfit(hw-1991.25,hy,1)[1]; b=ref-1991.25; A=np.c_[B,d.S[tmask]*T**2/2,d.C[tmask]*T**2/2]; ac=np.linalg.lstsq(A*W[:,None],s*W,rcond=None)[0][5:]; return np.array([p[2]-(p[0]-x0)/b,p[3]-(p[1]-y0)/b,*ac])
SM=dict(e=.9,d=.5,c=.7,b=.8); D3=d.t<2017.405; al=np.ones(len(d.t),bool)
for nm,((x,sx,y,sy),L) in sets.items():
    o=np.array([x-L[0],y-L[1]]); so=np.array([np.hypot(sx,L[2]),np.hypot(sy,L[3])]); m,ref=(D3,2016.) if nm=='DR3' else (al,2017.5); R=np.array([pred(m,ref,{k:max(.5,rng.normal(d.OUT[k][0],SM[k])) for k in SM},np.clip(rng.normal(1.47,.12),1.23,1.71)) for _ in range(600)]); pm,C=R[:,:2].mean(0),np.cov(R[:,:2].T); C0=np.diag(so**2); df=o-pm
    print('%s: anomaly (%.3f+-%.3f, %.3f+-%.3f), size %.3f mas/yr, chi2 against zero %.0f (2 dof) | planets b-e predict (%.3f+-%.3f, %.3f+-%.3f) | left over (%.3f, %.3f), chi2 %.1f (2 dof) | predicted acceleration (%.4f, %.4f) mas/yr2'%(nm,o[0],so[0],o[1],so[1],np.hypot(*o),o@np.linalg.solve(C0,o),pm[0],C[0,0]**.5,pm[1],C[1,1]**.5,*df,df@np.linalg.solve(C0+C,df),*R[:,2:].mean(0)))
y=d.w; A=np.c_[d.base,d.acc]; j=d.jit(A,y); p,N,*_=d.fit(A,y,j); print('my free acceleration, planets NOT removed: (%.4f+-%.4f, %.4f+-%.4f); Gaia orbit+acceleration solution (-0.0381+-0.0121, -0.0086+-0.0162)'%(p[5],N[5,5]**.5,p[6],N[6,6]**.5))
