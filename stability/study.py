"""REBOUND initial states and cumulative, time-weighted diagnostics. Times in yr from 2017.5."""
import ctypes as ct
import csv, itertools, math, random, time, json
from pathlib import Path
from math import radians, degrees
from geometry import TOTAL, MJ, ZU, INC, NODE, read_grid, angles, rebound

RS = 1.44 * 695700/149597870.7
RJ = 71492/149597870.7
PLANETS = 'edcb'
D = ct.c_double
native = Path(rebound.__libpath__).resolve().parent == Path('tmp/native').resolve()
C = ct.CDLL(str(Path('tmp/native/monitor.so' if native else 'monitor.so').resolve()))
class Stats(ct.Structure):
    _fields_ = ([(k,D*4) for k in 'lo hi last_in max_gap amin amax'.split()]+
                [(k,D*5) for k in 'emin emax efin'.split()]+
                [(k,D) for k in ('tilo tihi rmsmax qmin t tlow first_q first_rms '
                                 'energy0 errmax errend next_energy impact escape').split()]+
                [('prev_rv',D*36)])
C.init.argtypes=[ct.POINTER(D),ct.POINTER(D),D]
C.get_stats.argtypes=[ct.POINTER(rebound.Simulation),ct.POINTER(Stats)]
C.restore.argtypes=[ct.POINTER(Stats)]
for func in (C.init,C.get_stats,C.restore,C.observe): func.restype=None

def blank(m):
    s=rebound.Simulation()
    s.units=('yr','AU','Msun')
    s.integrator='ias15'
    s.add(m=m,r=RS)
    return s

def add_outer(s, elements):
    for m,a,e,i,O,w,M in elements:
        # REBOUND's default primary for adding an orbit is the interior COM.
        s.add(m=m,r=RJ,a=a,e=e,inc=i,Omega=O,omega=w,M=M)
    s.move_to_com()

def jacobi(s):
    return [[p.m,o.a,o.e,o.inc,o.Omega,o.omega,o.M] for p,o in zip(s.particles[1:],s.orbits())]

def compare(s,u):
    return max(abs(a-b) for p,q in zip(s.particles,u.particles)
               for a,b in zip(p.xyz+p.vxyz,q.xyz+q.vxyz))

def model():
    # Table 7 explicitly specifies *heliocentric* osculating elements.
    h=blank(TOTAL)
    for m,a,e,w,M in ZU:
        h.add(primary=h.particles[0],m=m*MJ,r=RJ,a=a,e=e,omega=radians(w),
              M=radians(M),inc=radians(INC),Omega=radians(NODE))
    h.move_to_com()
    els=jacobi(h)
    s=blank(TOTAL)
    add_outer(s,els)
    delta=compare(s,h)
    print('Table 7 -> Jacobi -> COM, max absolute component difference (au or au/yr)',delta)
    assert delta<1e-10
    print('1998.83 Jacobi elements [m,a,e,i,O,w,M], Msun, au and radians',els)
    e0=s.energy()
    s.integrate(2017.5-1998.83)
    print('18.67 yr IAS15 epoch shift, relative energy error',abs(s.energy()/e0-1))
    aligned=jacobi(s)
    Path('results/outer.json').write_text(json.dumps(dict(J1998=els,J2017=aligned),indent=2)+'\n')
    return aligned

def initial(cfg):
    outer=json.loads(Path('results/outer.json').read_text())['J2017']
    m=MJ*cfg.get('mass_mjup',0)
    s=blank(TOTAL-m)
    if m:
        s.add(m=m,r=RJ,a=cfg['a_au'],e=cfg['e'],inc=radians(cfg['inc']),
              Omega=radians(cfg['Omega']),omega=radians(cfg['omega']),M=radians(cfg['M']))
    add_outer(s,outer)
    for o,q in zip(s.orbits()[-4:],outer):
        assert abs(o.a-q[1])<1e-10 and abs(o.e-q[2])<1e-12
    return s

def start(s):
    lo=(D*4)(*(.9*a*(1-e) for m,a,e,w,M in ZU))
    hi=(D*4)(*(1.1*a*(1+e) for m,a,e,w,M in ZU))
    C.init(lo,hi,s.energy())
    s._heartbeat=ct.cast(C.observe,type(s._heartbeat))
    C.observe(ct.byref(s))

def collect(s):
    d=Stats()
    C.get_stats(ct.byref(s),ct.byref(d))
    assert abs(d.t-s.t)<1e-7 and d.escape>=0 and math.isfinite(d.errend)
    for j,o in enumerate(s.orbits()[-4:]):
        assert abs(d.efin[j+1]-o.e)<1e-9
    return d

def report(s,cfg,goal,elapsed):
    d=collect(s)
    names='S'+('f' if s.N==6 else '')+PLANETS
    why=''
    if d.impact:
        i,j=divmod(int(d.impact),10)
        why='impact_'+names[i]+names[j]
    elif d.escape:
        why='escape_'+names[int(d.escape)]
    elif d.t>=goal:
        # A permanent departure cannot be proven from a finite trajectory.
        # Require no return throughout at least the final 10 kyr.
        why='+'.join('distance_'+PLANETS[j] for j,x in enumerate(d.last_in) if d.t-x>=10000)
    strained='+'.join(x for x,test in [('q',d.first_q>=0),('rms',d.first_rms>=0)] if test)
    done=bool(why) or d.t>=goal
    outcome=('broken' if why else 'strained' if strained else 'intact') if done else ''
    out={k:cfg.get(k,'') for k in 'id group row node mass_mjup a_au e inc Omega omega M'.split()}
    out.update(goal_yr=goal,t_yr=s.t,outcome=outcome,reason=why or strained,
               share_e_le_02=d.tlow/d.t if s.N==6 and d.t else '',
               tilt_min=d.tilo if s.N==6 else '',tilt_max=d.tihi if s.N==6 else '',
               q_min=d.qmin if s.N==6 else '',rms_max=d.rmsmax,
               first_q_yr=d.first_q if d.first_q>=0 else '',first_rms_yr=d.first_rms if d.first_rms>=0 else '')
    for j,k in enumerate('f'+PLANETS):
        for field in ('emin','emax','efin'):
            out[k+'_'+field]=getattr(d,field)[j] if j or s.N==6 else ''
    for j,k in enumerate(PLANETS):
        out[k+'_outside_end_yr']=d.t-d.last_in[j]
        out[k+'_outside_max_yr']=d.max_gap[j]
        out[k+'_amin']=d.amin[j]
        out[k+'_amax']=d.amax[j]
    out.update(integrator=str(s.integrator.name.decode()),epsilon=float(s.integrator.epsilon),
               energy_rel_end=d.errend,energy_rel_peak_sampled=d.errmax,
               steps=s.steps_done,cpu_s=elapsed)
    return out

def write_csv(path,rows):
    temp=Path(str(path)+'.new')
    with temp.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys())
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(x,'.10g') if isinstance(x,float) else x for k,x in row.items()})
    temp.replace(path)

def control_a():
    assert 'max 3D residual' in Path('results/geometry.txt').read_text()
    model()
    cfg=dict(id='A',group='A')
    s=initial(cfg)
    start(s)
    t0=time.process_time()
    rows=[]
    print('initial',report(s,cfg,1000000,0))
    for t in (10**4,10**5,10**6,10**7):
        s.integrate(t)
        row=report(s,cfg,t,time.process_time()-t0)
        print('A',t,row['outcome'],row['energy_rel_end'],row['steps'],row['cpu_s'])
        if t>=10**6 or row['outcome']=='broken':
            rows.append(row)
            write_csv('results/runs.csv',rows)
            write_csv('results/A.csv',rows)
        if row['outcome']=='broken':break

if __name__=='__main__':control_a()
