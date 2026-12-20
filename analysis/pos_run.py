import json,numpy as np,re
from starlib import *
f=lambda x:float(x) if x not in('',None) else None
print('star | G | transits | RV minimum size, mas | rms 5-par -> with orbit (published P, e, Tp) | chi2 gain at 5-par jitter (criterion >25) ; gain in -2lnL | fitted size | w astrometry vs RV (mod 180) | inclination | verdict'); ok=0;T=0
for r in sorted(json.load(open('poscontrols.json')),key=lambda r:abs(float(r['sy_gaiamag'])-5.93)):
    P,e,w,tp=f(r['pl_orbper']),f(r['pl_orbeccen']),f(r['pl_orblper']),f(r['pl_orbtper'])
    if tp is None: print(r['pl_name'],'| no published periastron time in the default set: cannot be tested by the fixed rule'); continue
    s=S5('epochs/%s.csv'%r['gaia_dr3_id'].split()[-1]); e=e or 0.; O=s.orb(P/365.25,e,2000+(tp-2451545)/365.25); j=s.jit(s.B,s.w); p,N,L0,r0,c0=s.fit(s.B,s.w,j); A=np.c_[s.B,O]; _,_,_,_,c1=s.fit(A,s.w,j); j1=s.jit(A,s.w); p,N,L1,r1,_=s.fit(A,s.w,j1); a0=a0of(p[5:]); er=a0err(p[5:],N[5:,5:]); ww,i=campbell(p[5:]); g=c0-c1; good=g>25 and a0>=r['amin']-2*er; ok+=good;T+=1
    print('%s | %.2f | %d | %.3f | %.3f -> %.3f | %.0f ; %.0f | %.3f+-%.3f | %.0f vs %s | %.0f | %s'%(r['pl_name'],float(r['sy_gaiamag']),len(s.t),r['amin'],r0.std(),r1.std(),g,L0-L1,a0,er,ww,'%.0f'%(w%180) if w is not None else '?',i,'SURVIVES' if good else 'no'))
print('survive by the fixed rule: %d of %d testable'%(ok,T))
