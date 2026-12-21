"""Run from this directory under scoped.sh. Persist whole IAS15 states and cumulative diagnostics."""
import sys, struct, itertools, collections
from experiment import (Path, ct, Stats, C, collect, write_csv, initialize, output, b_configs,
                        MYR, ROOT, LA, TOTAL, INC, NODE, read_grid, angles, rebound,
                        time, csv, math, json, random, os, mp)
from study import native
GRID=read_grid()
DEADLINE=int(os.getenv("CAMPAIGN_END",1797788085+8*3600-120))  # 2026-12-21 01:32:45 UTC
CHECK=Path('tmp/states')
SEED=87992026
EPS=1e-8
def rows_of(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def controls():
    cases=rows_of(ROOT/'A.csv')+rows_of(ROOT/'A10.csv')
    for a in cases:
        a.update(model='Zurlo1',star_msun=TOTAL,loss_i=0,disruption_ii=int(a['outcome']=='broken'))
    b=rows_of(ROOT/'B.csv')
    for g in ('B','Btotal'):
        for goal in (MYR,10*MYR):
            ok=[r for r in b if r['group']==g and int(r['goal_yr'])==goal and r['outcome'] in ('intact','strained')]
            if len(ok)<.9*len(LA):
                raise RuntimeError(f'STOP: {g} at {goal} has only {len(ok)} of {len(LA)} survivors')
    return cases+b

def high_e_grid():
    return [{k:float(v) for k,v in row.items()} for row in rows_of('tilted_orbits_e02_06.csv')]

ECC=high_e_grid()
def config(idx,k,extra=False):
    r=(ECC if extra else GRID)[idx-1]
    m=r['mass_mjup']
    model=min(LA,key=lambda t: abs(LA[t][0][0]-m))
    if k==0:
        # Flatten at fixed longitude of periapse, identical for both astrometric nodes.
        i,O,w=INC,NODE,(r['Omega_deg']+r['w_star_deg']+180-NODE)%360
    else:
        i,O,w=angles(r,k)
    group=('E' if extra else '')+('T' if k else 'C')
    return dict(id=group+f'{idx:04d}_{k}', group=group,
                row=idx,node=k or '',model=model,mass_mjup=m,a_au=r['a_au'],e=r['e'],
                inc=i,Omega=O,omega=w,M=r['M0_deg_2017.5'])

def order(heavy):
    # Preselect row order independently of dynamics. Interleave the mass bins.
    rng=random.Random(SEED+heavy)
    bins=collections.defaultdict(list)
    for j,r in enumerate(GRID,1):
        if (r['mass_mjup']>=8)==heavy:
            bins[r['mass_mjup']].append(j)
    for b in bins.values(): rng.shuffle(b)
    return [j for batch in itertools.zip_longest(*(bins[k] for k in sorted(bins,reverse=True))) for j in batch if j]

def start_run(cfg,eps=EPS):
    s=initialize(cfg)
    s.integrator.epsilon=eps
    grid=ECC if cfg['group'].startswith('E') else GRID
    target=grid[cfg['row']-1][f"I{cfg['node']}_deg"] if cfg['node'] else 0
    assert abs(collect(s).tilo-target)<.006
    return s

def save(s,path,elapsed):
    stats=collect(s)
    s._heartbeat=type(s._heartbeat)()
    buf=s.__reduce__()[1][0]
    s._heartbeat=ct.cast(C.observe,type(s._heartbeat))
    tmp=path.with_suffix('.new')
    tmp.write_bytes(struct.pack('d',elapsed)+bytes(stats)+buf)
    tmp.replace(path)

def restore(path):
    b=path.read_bytes()
    cpu,=struct.unpack('d',b[:8])
    d=Stats.from_buffer_copy(b,8)
    s=rebound.Simulation(b[8+ct.sizeof(d):])
    s._heartbeat=ct.cast(C.observe,type(s._heartbeat))
    C.restore(ct.byref(d))
    assert s.t==d.t and collect(s).errend==d.errend
    return s,cpu

def run_one(job):
    cfg,goal=job
    path=CHECK/(cfg['id']+'.state')
    if path.exists():
        s,cpu=restore(path)
    else:
        assert goal==MYR
        # Identical native first segment, with an irreversible stop before 100 kyr.
        if cfg['id'] in TERMINAL:
            r=TERMINAL[cfg['id']]
            for k,v in cfg.items():
                assert str(v)==r[k] or float(v)==float(r[k])
            return dict(r,goal_yr=goal,t_yr=float(r['t_yr']),cpu_s=float(r['cpu_s']),
                        energy_rel_peak_sampled=float(r['energy_rel_peak_sampled']))
        s,cpu=start_run(cfg),0
    assert s.integrator.epsilon==EPS and s.t<=goal
    t0=time.process_time()-cpu
    while s.t<goal:
        if time.time()>=DEADLINE:
            break
        d=collect(s)
        if d.escape or d.impact: break
        s.integrate(min(goal,s.t+100000))
        save(s,path,time.process_time()-t0)
    if not s.t: return None
    return output(s,cfg,goal,time.process_time()-t0)

TERMINAL={r['id']:r for r in rows_of(ROOT/'ias15_native.csv')
          if r['reason']=='impact_Sf' and float(r['t_yr'])<100000 and float(r['epsilon'])==EPS}

def samples(tag,idx):
    # Fixed before production tilts. Sample rows without replacement, never
    # redraw after seeing a break. First 20 random controls also target 40 Myr.
    selected=random.Random(SEED+10).sample(sorted(idx),60)
    grid=ECC if tag=='ecc' else GRID
    manifest=[dict(row=j,mass_mjup=grid[j-1]['mass_mjup'],a_au=grid[j-1]['a_au'],
                   to10=1,to40=int(i<20)) for i,j in enumerate(selected)]
    path=ROOT/('sample_C_'+tag+'.csv')
    if path.exists():
        saved=rows_of(path)
        assert len(saved)==len(manifest) and all(
            all(float(a[k])==v for k,v in b.items()) for a,b in zip(saved,manifest))
        return [int(r['row']) for r in saved]
    write_csv(path,manifest)
    return selected

def eccentric_sample():
    candidates=[j for j,r in enumerate(ECC,1) if r['mass_mjup']>=8]
    assert len(ECC)==13869 and len(candidates)==2312 and all(ECC[j-1]['e']==.6 for j in candidates)
    idx=random.Random(SEED+600).sample(candidates,300)
    saved=rows_of(ROOT/'sample_e02_06.csv')
    assert [int(r['row']) for r in saved]==idx
    assert all(all(float(r[k])==v for k,v in ECC[j-1].items()) for r,j in zip(saved,idx))
    return [int(r['row']) for r in saved]

def run():
    assert native and len(os.sched_getaffinity(0))<=10
    if time.time()>=DEADLINE:sys.exit("Campaign time expired. No files changed.")
    cg=Path('/sys/fs/cgroup'+Path('/proc/self/cgroup').read_text().strip().split('::')[-1])
    assert int((cg/'memory.max').read_text())<=16*1024**3
    print(time.ctime(),cg,os.sched_getaffinity(0),rebound.__libpath__,time.ctime(DEADLINE),flush=True)
    CHECK.mkdir(exist_ok=True)
    results=controls()
    completed={}
    partial={}
    path=ROOT/'runs.csv'
    if path.is_file():
        for r in rows_of(path):
            if r['group'] in ('C','T','EC','ET'):
                key=(r['id'],int(r['goal_yr']))
                if r['outcome']:
                    results.append(r)
                    completed[key]=r
                else:
                    partial[key]=r
    write_csv(path,results+list(partial.values()))
    def stage(pool,name,configs,goal,long_controls=()):
        # Do not propagate a broken system. It stays broken for cumulative counts.
        def remaining(configs,target):
            prev={MYR:[],10*MYR:[MYR],40*MYR:[MYR,10*MYR]}[target]
            for cfg in configs:
                key=cfg['id']
                if (key,target) in completed: continue
                if any(completed[key,h]['outcome']=='broken' for h in prev): continue
                yield cfg,target
        jobs=list(remaining(configs,goal))
        # Independent equal-length C follow-ups share the pool with the
        # 10 Myr extensions. No tilted 40 Myr draw until all survivors finish.
        for i,job in enumerate(remaining(long_controls,40*MYR)):
            jobs.insert(5*i,job)
        print(time.ctime(),name,'queued',len(jobs),flush=True)
        if not jobs: return True
        pending=collections.deque()
        it=iter(jobs)
        count=0
        while True:
            while len(pending)<10 and time.time()<DEADLINE:
                job=next(it,None)
                if not job:break
                pending.append(pool.apply_async(run_one,(job,)))
            if not pending:break
            task=pending.popleft()
            if not task.ready():
                pending.append(task)
                time.sleep(.06)
                continue
            r=task.get()
            if not r:continue
            partial.pop((r['id'],r['goal_yr']),None)
            if r['outcome']:
                completed[r['id'],r['goal_yr']]=r
                count+=1
            results.append(r)
            print(time.ctime(),name,count,len(jobs),r['id'],r['goal_yr'],r['outcome'] or 'partial',r['reason'],
                  'yr',round(r['t_yr']),'err',format(r['energy_rel_peak_sampled'],'.2g'),
                  'cpu',round(r['cpu_s'],1),'peakMB',round(int((cg/'memory.peak').read_text())/1e6,1),flush=True)
            write_csv(path,results+list(partial.values()))
        print(time.ctime(),name,'complete',count,'of',len(jobs),flush=True)
        return count==len(jobs)
    with mp.get_context('fork').Pool(10) as pool:
        for tag in ('high','ecc','low'):
            extra=tag=='ecc'
            idx=eccentric_sample() if extra else order(tag=='high')
            def case(j,k):return config(j,k,extra)
            if tag!='low':
                assert len(idx)==(300 if extra else 484)
                if not stage(pool,tag+'-1C',[case(j,0) for j in idx],MYR):break
                if '--finish-c1' in sys.argv: break
                selected=samples(tag,idx)
                if not stage(pool,tag+'-1T',[case(j,k) for j in idx for k in (1,2)],MYR):break
            else:
                if not stage(pool,tag+'-1',[case(j,k) for j in idx for k in (0,1,2)],MYR):break
                selected=samples(tag,idx)
            if not stage(pool,tag+'-10C',[case(j,0) for j in selected],10*MYR):break
            if not stage(pool,tag+'-10+40C',[case(j,k) for j in idx for k in (0,1,2)],10*MYR,
                         [case(j,0) for j in selected[:20]]):break
            eligible=[case(j,k) for j in idx for k in (1,2)
                      if completed.get((case(j,k)['id'],10*MYR),{}).get('outcome') in ('intact','strained')]
            chosen=random.Random(SEED+40).sample(eligible,min(50,len(eligible)))
            write_csv(ROOT/('sample40_'+tag+'.csv'),chosen)
            follow=[case(j,0) for j in dict.fromkeys(r['row'] for r in chosen)]+chosen
            if not stage(pool,tag+'-40',follow,40*MYR):break
    print(time.ctime(),'end, peak memory bytes',(cg/'memory.peak').read_text(),flush=True)

if __name__=='__main__':run()
