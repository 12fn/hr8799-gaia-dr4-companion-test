"""Preflight on all high-mass cases, without stepping any simulation."""
from campaign import order, config, start_run, collect, GRID, TOTAL, INC, NODE, LA, MYR, EPS, ct
from geometry import mutual, MJ, star
from math import dist, radians, sqrt
from study import RS
from experiment import output
from collections import Counter
counts=Counter()
resid=0
for j in order(True):
    row=GRID[j-1]
    for k in (0,1,2):
        cfg=config(j,k)
        s=start_run(cfg)
        p,q=s.particles[:2]
        assert abs(p.m+q.m-TOTAL)<1.e-15
        assert abs((cfg['omega']+cfg['Omega']-row['Omega_deg']-row['w_star_deg']-180+180)%360-180)<1e-8
        if k:
            x,y,z=star(row,radians(cfg['M']))
            calc=[(a-b)*q.m/TOTAL for a,b in zip(p.xyz,q.xyz)]
            resid=max(resid,dist([x,y,z if k==1 else -z],calc))
        counts[cfg['model'],k]+=1
print('cases',counts)
print('largest f-induced reflex position discrepancy (au)',resid)
assert resid<1.e-12
