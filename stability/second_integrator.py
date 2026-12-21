"""Second integrator for the retrograde HR 8799 cases: WHFast (fixed step, 11th-order corrector), own set-up from Lagrange et al. Table 4 model 10.
The main campaign used IAS15. Starting orbits of f are read from its runs*.csv; none of its code is used."""
import csv, sys, math, time, numpy as np, rebound
from multiprocessing import Pool
import os; S=os.path.join(os.path.dirname(os.path.abspath(__file__)),'results','')
MJ=0.00095458; I,O=math.radians(26.873),math.radians(62.185)
L10=[(7.41,16.0416713,.1295599,5.3829344,.7691292),(9.19,25.6852462,.1052987,3.9364041,4.8524084),(7.80,42.4208626,.0360010,2.2607138,.7899586),(5.80,70.8284902,.0090593,5.2904446,3.7036741)]
def build(r):
    s=rebound.Simulation(); s.units=('yr','AU','Msun'); m=float(r['mass_mjup'])*MJ
    s.add(m=1.47-m); g=lambda k: math.radians(float(r[k]))
    s.add(m=m,a=float(r['a_au']),e=float(r['e']),inc=g('inc'),Omega=g('Omega'),omega=g('omega'),M=g('M'))
    for mm,a,e,w,M in L10: s.add(m=mm*MJ,a=a,e=e,inc=I,Omega=O,omega=w,M=M)
    s.move_to_com(); return s
vec=lambda v: np.array([v.x,v.y,v.z])
def L(s,idx):
    v=np.zeros(3); o=s.orbits()
    for i in idx: v+=s.particles[i].m*vec(o[i-1].hvec)
    return v
def one(job):
    r,T,dt,integ=job; s=build(r); s.integrator=integ
    if integ=='whfast': s.dt=dt; s.integrator.safe_mode=0; s.integrator.corrector=11
    E=s.energy(); t0=time.time(); n=int(T/250); low=0; emax=0; tmin=999; tmax=0; ob=[0]*4; rms=0; stop=''
    for k in range(1,n+1):
        s.integrate(k*T/n,exact_finish_time=0)
        if integ=='whfast': s.synchronize()
        o=s.orbits(); e=o[0].e; emax=max(emax,e); low+=e<=.2
        h=vec(o[0].hvec); H=L(s,(2,3,4,5)); t=math.degrees(math.acos(np.clip(h@H/np.linalg.norm(h)/np.linalg.norm(H),-1,1))); tmin=min(tmin,t); tmax=max(tmax,t)
        ob=[max(x,q.e) for x,q in zip(ob,o[1:])]
        if not (0<=e<.98) or any(q.e>.6 or q.a<0 for q in o[1:]): stop=f'BROKE t={s.t:.0f}'; break
    return r['id'],r['mass_mjup'],T,dt,integ,stop or 'intact',round(low/k,4),round(emax,4),round(tmin,2),round(tmax,2),[round(x,3) for x in ob],abs(s.energy()/E-1),round(time.time()-t0)
if __name__=='__main__':
    rows={}
    for f in('runs.csv','posthoc/runs10.csv'):
        for r in csv.DictReader(open(S+f)):
            if r['goal_yr']=='10000000' or r['id'] not in rows: rows[r['id']]=r
    ids=sys.argv[3].split(','); T=float(sys.argv[1]); dt=float(sys.argv[2]); integ=sys.argv[4] if len(sys.argv)>4 else 'whfast'
    with Pool(6) as p:
        for out in p.imap_unordered(one,[(rows[i],T,dt,integ) for i in ids]):
            r=rows[out[0]]; print(out,'| IAS15:',r['outcome'],r['t_yr'],r['share_e_le_02'][:6],r['f_emax'][:6],r['tilt_min'][:6],r['tilt_max'][:6],flush=True)
