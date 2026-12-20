import urllib.request,urllib.parse,csv,io,json,time
from dr4_query import q
def rq(s,n=5):
    for k in range(n):
        try: return q(s,120)
        except Exception as e: print('retry',k,str(e)[:60].replace('\n',' '),flush=True); time.sleep(8)
    raise SystemExit('gave up')
A=rq("SELECT source_id,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE phot_g_mean_mag BETWEEN 5.3 AND 6.6 AND bp_rp BETWEEN 0.0 AND 0.8 AND parallax>4.5"); ids=[r['source_id'] for r in A]; print('DR3 superset',len(ids),flush=True); P=[]; D={}
for i in range(0,len(ids),150):
    L=','.join(ids[i:i+150]); P+=rq(f"SELECT source_id,ra,dec,parallax,phot_g_mean_mag,bp_rp FROM gaiadr4.gaia_source WHERE source_id IN ({L})")
    for r in rq(f"SELECT source_id,astrometric_matched_transits FROM gaiadr4.all_source_astrometry WHERE source_id IN ({L})"): D[r['source_id']]=int(r['astrometric_matched_transits'] or 0)
f=lambda x:float(x) if x else -99
P=[p for p in P if 5.6<=f(p['phot_g_mean_mag'])<=6.3 and .1<=f(p['bp_rp'])<=.65 and f(p['parallax'])>5]
for p in P: p['ntr']=D.get(p['source_id'],0)
C=sorted((p for p in P if 45<=p['ntr']<=75),key=lambda p:abs(float(p['phot_g_mean_mag'])-5.93)); json.dump(C,open('controls_pool.json','w')); print('after DR4 mag/colour/parallax cuts',len(P),'after transit cut',len(C),[(c['source_id'],c['phot_g_mean_mag'],c['ntr']) for c in C[:4]])
