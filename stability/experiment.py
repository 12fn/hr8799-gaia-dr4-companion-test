"""Amendment 1. Table 4 in increasing distance, angles in radians."""
from study import (Path, ct, D, Stats, C, blank, add_outer, report, collect, write_csv,
                   TOTAL, MJ, RJ, INC, NODE, read_grid, angles, rebound, radians, degrees)
from bench_lib import LA
import time, csv, math, json, random, os, multiprocessing as mp
LA['L18']=[(18.,3.1681943,.0006506,4.8753266,5.2670112),
 (7.41,16.1433497,.1357468,5.3962875,.3582453),
 (9.19,25.5549170,.1035681,3.7826577,1.6325841),
 (7.80,42.4177365,.0365410,5.3042007,5.7120606),
 (5.80,70.9726321,.0067672,2.1919092,5.8380444)]
MYR=10**6
ROOT=Path('results')
def b_configs():
    for group in ('B','Btotal'):
        for key,table in LA.items():
            m,a,e,w,M=table[0]
            yield dict(id=group+'_'+key, group=group, model=key, mass_mjup=m,a_au=a,
                       e=e,inc=INC,Omega=NODE,omega=degrees(w),M=degrees(M))

def initialize(cfg):
    table=LA[cfg['model']]
    m=cfg['mass_mjup']*MJ
    s=blank(TOTAL if cfg['group']=='B' else TOTAL-m)
    # A single rigid rotation of the Laplace plane onto the reference plane.
    f=[m,cfg['a_au'],cfg['e'],*[radians(cfg[x]) for x in ('inc','Omega','omega','M')]]
    if cfg['group'] in ('B','Btotal'): f[5:]=table[0][3:]
    els=[f]+[[m*MJ,a,e,radians(INC),radians(NODE),w,M] for m,a,e,w,M in table[1:]]
    add_outer(s,els)
    for o,el in zip(s.orbits(),els):
        for x,y in zip([o.a,o.e,o.inc,o.Omega,o.omega,o.M],el[1:]):
            assert abs(math.remainder(x-y,2*math.pi))<1.e-9 and abs(o.a-el[1])<1e-10
    lo=(D*4)(*(.9*a*(1-e) for m,a,e,w,M in table[1:]))
    hi=(D*4)(*(1.1*a*(1+e) for m,a,e,w,M in table[1:]))
    C.init(lo,hi,s.energy())
    s._heartbeat=ct.cast(C.observe,type(s._heartbeat))
    C.observe(ct.byref(s))
    return s

def output(s,cfg,goal,cpu):
    r=report(s,cfg,goal,cpu)
    reason=r['reason']
    hit=reason.removeprefix('impact_') if reason.startswith('impact_') else ''
    loss=reason=='escape_f' or 'f' in hit
    disrupted=(reason.startswith('distance_') or
               reason.startswith('escape_') and not loss or any(k in hit for k in 'edcb'))
    assert (loss or disrupted)==(r['outcome']=='broken')
    r.update(model=cfg['model'],star_msun=s.particles[0].m,
             loss_i=int(loss),disruption_ii=int(disrupted))
    return r

def b_runner(cfg):
    s=initialize(cfg)
    cpu=time.process_time()
    rows=[]
    for goal in (MYR,10*MYR):
        s.integrate(goal)
        row=output(s,cfg,goal,time.process_time()-cpu)
        rows.append(row)
        write_csv(ROOT/(cfg['id']+'.csv'),rows)
        print(time.ctime(),cfg['id'],goal,row['outcome'],row['reason'],row['energy_rel_end'],row['steps'],row['cpu_s'],flush=True)
        if row['outcome']=='broken': break
    return rows

if __name__=='__main__':
    assert 'max 3D residual' in (ROOT/'geometry.txt').read_text()
    assert 'intact' in (ROOT/'A.csv').read_text()
    print(time.ctime(),os.sched_getaffinity(0),Path('/proc/self/cgroup').read_text(),flush=True)
    with mp.get_context('fork').Pool(10) as pool:
        rows=pool.map(b_runner,b_configs())
    write_csv(ROOT/'B.csv',[r for batch in rows for r in batch])
