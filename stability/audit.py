"""Read-only checks against the actual saved states. Run only after shutdown."""
import campaign as c
from collections import Counter
from pathlib import Path

assert c.native and len(c.os.sched_getaffinity(0))<=10
file=c.ROOT/'runs.csv'
assert file.read_bytes().startswith((c.ROOT/'pre_resume.csv').read_bytes())
rows=c.rows_of(file)
print('Unchanged original prefix, bytes',(c.ROOT/'pre_resume.csv').stat().st_size)
assert len({(r['id'],r['goal_yr']) for r in rows})==len(rows)
latest={r['id']:r for r in rows if r['group'] in ('C','T')}
assert len(latest)==3*484
paths={p.stem:p for p in c.CHECK.glob('*.state')}
assert paths.keys()==latest.keys()-c.TERMINAL.keys()
for key,r in latest.items():
    if key in c.TERMINAL:
        assert r==dict(c.TERMINAL[key],goal_yr='1000000')
        continue
    s,cpu=c.restore(paths[key])
    cfg=c.config(int(r['row']),int(r['node'] or 0))
    check=c.output(s,cfg,int(r['goal_yr']),cpu)
    for k,v in check.items():
        if k=='cpu_s':continue
        expected=format(v,'.10g') if isinstance(v,float) else str(v)
        assert expected==r[k],(key,k,expected,r[k])
print('Latest states verified',len(paths),'terminal validations verified',len(c.TERMINAL))
assert all(p.stat().st_size<5000000 for p in c.ROOT.glob('*') if p.is_file())
for h in (1,10,40):
    for g in ('C','T'):
        outcomes=Counter(r['outcome'] or 'partial' for r in rows
                         if r['group']==g and int(r['goal_yr'])==h*c.MYR)
        print(h,'Myr',g,'direct records',dict(outcomes))
for r in rows:
    if not r['outcome']:print('partial',r['id'],r['t_yr'],r['goal_yr'])
print('All files in results under 5 MB. Verified',len(rows),'unique records.')
