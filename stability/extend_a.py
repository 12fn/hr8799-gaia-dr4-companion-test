"""Keep results/A.csv verbatim. Recreate its REBOUND state and continue to 10 Myr."""
import time,csv
from study import initial,start,report,write_csv
cfg={'id':'A','group':'A'}
s=initial(cfg)
start(s)
t0=time.process_time()
for t in (10000,100000,1000000):s.integrate(t)
r=report(s,cfg,10**6,time.process_time()-t0)
with open('results/A.csv') as f:
    orig,=csv.DictReader(f)
for k,v in r.items():
    if k!='cpu_s':
        expected=format(v,'.10g') if isinstance(v,float) else str(v)
        assert orig[k]==expected,(k,orig[k],expected)
print('matched the saved 1 Myr row for every field except runtime')
s.integrate(10**7)
r=report(s,cfg,10**7,time.process_time()-t0)
write_csv('results/A10.csv',[r])
print(r['outcome'],r['reason'],r['energy_rel_end'],r['cpu_s'])
