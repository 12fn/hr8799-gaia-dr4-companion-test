"""Diagnostics, all post hoc. (1) HD 8673 with P, e, Tp refined. (2) Injection failures by period."""
import numpy as np,json
from starlib import *
from scipy.optimize import minimize
for nm,sid,P,e,tp in (('HD 8673 b','317350357498173312',1644.69,.73,2451132.902),('HD 50554 b','3380479015342121600',1240.,.482,2455567.),('HD 33564 b','553480551264062848',388.,.34,2452603.),('HD 10697 b','95652018353917056',1075.38,.104,2449333.898)):
    s=S5(f'epochs/{sid}.csv'); tp=2000+(tp-2451545)/365.25; tp+=np.round((2017.5-tp)/(P/365.25))*P/365.25; j=.06; f=lambda x:s.fit(np.c_[s.B,s.orb(x[0]/365.25,min(max(x[1],0),.95),x[2])],s.w,j)[4]; r=min((minimize(f,[P*k,e2,tp+q*P/365.25],method='Nelder-Mead',options=dict(maxiter=900)) for k in(.95,1,1.05) for e2 in (e,) for q in (-.1,0,.1)),key=lambda r:r.fun); A=np.c_[s.B,s.orb(r.x[0]/365.25,r.x[1],r.x[2])]; p,N,_,rr,c=s.fit(A,s.w,j); print('%s refined: P %.0f d e %.2f size %.3f+-%.3f mas w %.0f i %.0f rms %.3f | published P %.0f e %.2f'%(nm,r.x[0],r.x[1],a0of(p[5:]),a0err(p[5:],N[5:,5:]),*campbell(p[5:]),rr.std(),P,e))
J=json.load(open('inject.json'))
for k,v in J.items():
    R=np.array(v); pull=abs(R[:,6]-R[:,3])/R[:,7]
    print(k,[('P %.1f-%.1f'%(lo,hi),int(z.sum()),'2sig %.0f%%'%(100*(pull[z]<2).mean()),'median size ratio %.3f'%np.median(R[z,6]/R[z,3])) for lo,hi in ((0,1.0),(1.0,2.6),(2.6,5.2),(5.2,8),(8,20)) for z in [(R[:,2]>=lo)&(R[:,2]<hi)] if z.sum()>5])
