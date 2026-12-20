"""Post hoc: what happens in DR4 to bright stars that DR3 flagged like HR 8799? Whole pool of CONTROLS.md rules 1-3 (no vetting)."""
import json,numpy as np
from dr4_query import q
C=json.load(open('controls_pool.json')); I=[c['source_id'] for c in C]; A={};B={}
for i in range(0,len(I),120):
    L=','.join(I[i:i+120])
    for r in q(f"SELECT source_id,ruwe,astrometric_excess_noise FROM gaiadr3.gaia_source WHERE source_id IN ({L})"): A[r['source_id']]=r
    for r in q(f"SELECT source_id,ruwe,astrometric_excess_noise FROM gaiadr4.all_source_astrometry WHERE source_id IN ({L})"): B[r['source_id']]=r
v=[(float(A[i]['ruwe']),float(B[i]['ruwe']),float(A[i]['astrometric_excess_noise']),float(B[i]['astrometric_excess_noise']),i) for i in I if i in A and i in B and A[i]['ruwe'] and B[i]['ruwe'] and i!='2832463659640297472']; v=np.array([x[:4] for x in v]); print('stars',len(v))
for lo,hi in ((0,1.1),(1.1,1.3),(1.3,1.7),(1.7,3),(3,99)):
    z=v[(v[:,0]>=lo)&(v[:,0]<hi)]; print('DR3 RUWE %.1f-%.1f: %d stars; DR4 RUWE median %.2f, 16-84%% %.2f-%.2f; DR4 RUWE<1.2: %d; DR4 excess noise median %.3f (DR3 %.3f) mas'%(lo,hi,len(z),np.median(z[:,1]),*np.percentile(z[:,1],[16,84]),(z[:,1]<1.2).sum(),np.median(z[:,3]),np.median(z[:,2])))
z=v[(v[:,0]>=1.3)&(v[:,0]<1.7)]; print('each, DR3->DR4 RUWE:',[(round(a,2),round(b,2)) for a,b in z[:,:2]])
