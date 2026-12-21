"""POST HOC only. Run with the native library via scoped.sh and CAMPAIGN_END."""
from pathlib import Path
import os, shutil, time
import numpy as np
import campaign as c

OUT = c.ROOT/'posthoc'
BASE = c.CHECK
SEED = 20261221
M = c.MYR
original = {(r['id'], int(r['goal_yr'])): r for r in c.rows_of(c.ROOT/'runs.csv')}
cases = {}
for j, row in enumerate(c.GRID, 1):
    for k in (1, 2):
        if row['mass_mjup'] >= 8 and row[f'I{k}_deg'] > 141:
            cfg = c.config(j, k)
            cases[cfg['id']] = cfg
assert len(cases) == 46 and all(original[i,M]['outcome']=='intact' for i in cases)
known = {i:original[i,10*M] for i in cases if original.get((i,10*M),{}).get('outcome')}
assert len(known) == 6

def log(*args):
    print(time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), *args, flush=True)

def states(h):
    return Path('tmp')/f'posthoc{h}'

def verify(path, r):
    s, cpu = c.restore(path)
    cfg = c.config(int(r['row']), int(r['node'] or 0))
    for k, v in c.output(s, cfg, int(r['goal_yr']), cpu).items():
        if k != 'cpu_s':
            assert r[k] == (format(v, '.10g') if isinstance(v,float) else str(v)), (path,k,v,r[k])

def manifest(name, rows):
    path = OUT/name
    if path.exists():
        assert c.rows_of(path)==[{k:str(v) for k,v in r.items()} for r in rows]
    else:
        c.write_csv(path, rows)

def draw(ten):
    assert ten.keys()==cases.keys() and all(r['outcome'] for r in ten.values())
    ok = sorted(i for i,r in ten.items() if r['outcome'] in ('intact','strained'))
    heavy = [i for i in ok if cases[i]['mass_mjup'] in (9,10)]
    eight = [i for i in ok if cases[i]['mass_mjup']==8]
    assert len(heavy)<=20<=len(heavy)+len(eight)
    return heavy + np.random.default_rng(SEED).choice(eight, size=20-len(heavy), replace=False).tolist()

def stage(h, ids, prev):
    c.CHECK = states(h)
    c.CHECK.mkdir(exist_ok=True)
    path = OUT/f'runs{h}.csv'
    saved = {r['id']:r for r in c.rows_of(path)} if path.exists() else {}
    assert saved.keys()<=set(ids)
    jobs = []
    for i in ids:
        dest = c.CHECK/(i+'.state')
        if saved.get(i,{}).get('outcome'):
            verify(dest, saved[i])
            continue
        assert not original.get((i,h*M),{}).get('outcome')
        assert prev[i]['outcome'] in ('intact','strained')
        if not dest.exists():
            src = BASE if h==10 or i in known else states(10)
            verify(src/dest.name, prev[i])
            shutil.copyfile(src/dest.name, dest)
        jobs.append((cases[i],h*M))
    log(h,'Myr queued',len(jobs), ' '.join(cfg['id'] for cfg,_ in jobs))
    if jobs:
        with c.mp.get_context('fork').Pool(10) as pool:
            for r in pool.imap_unordered(c.run_one, jobs, chunksize=1):
                saved[r['id']] = r
                c.write_csv(path,[saved[i] for i in ids if i in saved])
                log(h,len(saved),r['id'],r['outcome'] or 'partial',r['reason'],r['t_yr'],r['cpu_s'])
    saved = {r['id']:r for r in c.rows_of(path)}
    for i,r in saved.items():
        verify(c.CHECK/(i+'.state'), r)
    log(h,'Myr verified',len(saved),'peak bytes',(cg/'memory.peak').read_text().strip())
    return saved

if __name__=='__main__':
    cg = Path('/sys/fs/cgroup'+Path('/proc/self/cgroup').read_text().strip().split('::')[-1])
    assert int((cg/'memory.max').read_text()) <= 16*1024**3
    assert c.native and len(os.sched_getaffinity(0))<=10 and time.time()<c.DEADLINE
    log(cg,os.sched_getaffinity(0),c.rebound.__libpath__,c.EPS, 'deadline',c.DEADLINE)
    log('Before integrations: all surviving 9 and 10 MJ, then default_rng seed',SEED,
        'choice without replacement from sorted surviving 8 MJ ids to 20; numpy',np.__version__)
    todo = sorted(cases.keys()-known.keys())
    manifest('plan10.csv',[dict(id=i,source='existing' if i in known else 'extend',seed40=SEED)
                           for i in sorted(cases)])
    ten = known | stage(10,todo,{i:original[i,M] for i in todo})
    if all(r['outcome'] for r in ten.values()) and time.time()<c.DEADLINE:
        ids = draw(ten)
        manifest('sample40.csv',[dict(order=n,id=i,mass_mjup=int(cases[i]['mass_mjup']),seed=SEED)
                                 for n,i in enumerate(ids,1)])
        stage(40,ids,ten)
    log('end')
