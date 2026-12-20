"""Apply CONTROLS.md rule 4 to the magnitude-ordered pool using only pre-DR4 catalogues. No DR4 quality column is requested."""
import json,csv,io,urllib.request,urllib.parse,time
from dr4_query import q
def viz(cat,cons,cols):
    u='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urllib.parse.urlencode([('-source',cat),('-out.max','500')]+cons+[('-out',c) for c in cols])
    for k in range(4):
        try: t=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research-scout/0.1'}),timeout=60).read().decode(errors='replace'); break
        except Exception as e: time.sleep(8); t=None
    if t is None: raise SystemExit('VizieR mirror failed for '+cat)
    L=[l for l in t.splitlines() if l and l[0]!='#']; time.sleep(.4)
    if '**** No object' in t or len(L)<4: return []
    h=L[0].split('\t'); return [dict(zip(h,[z.strip() for z in l.split('\t')])) for l in L[3:]]
C=json.load(open('controls_pool.json'))[:90]; L=','.join(c['source_id'] for c in C)
x={r['source_id']:r for r in q(f"SELECT source_id,non_single_star,ruwe FROM gaiadr3.gaia_source WHERE source_id IN ({L})")}
hip={r['source_id']:r['original_ext_source_id'] for r in q(f"SELECT source_id,original_ext_source_id FROM gaiadr3.hipparcos2_best_neighbour WHERE source_id IN ({L})")}; print('DR3 rows',len(x),'HIP ids',len(hip),flush=True)
pl={r['h'].split()[-1] for r in csv.DictReader(io.StringIO(urllib.request.urlopen('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urllib.parse.urlencode(dict(query="select distinct gaia_dr3_id as h from ps where sy_gaiamag<7",format='csv')),timeout=120).read().decode())) if r['h']}
keep=[]; log=[]
for c in C:
    if len(keep)==20: break
    i=c['source_id']; h=hip.get(i); why=[]; nm=sp=''; pos=[('-c','%s %s'%(c['ra'],('+' if float(c['dec'])>0 else '')+c['dec'])),('-c.rs','15')]
    if i not in x: why.append('no DR3 row')
    elif int(x[i]['non_single_star'] or 0)>0: why.append('DR3 non-single')
    if i in pl: why.append('known planet host')
    if not h: why.append('no HIP number')
    if not why:
        k=viz('J/A+A/657/A7/tablea1',[('HIP',h)],['Name','SpType','snrPMaH2EG3b','GaiaEDR3'])
        if not k or not k[0]['snrPMaH2EG3b']: why.append('no PMa value')
        else:
            nm,sp,f=k[0]['Name'],k[0]['SpType'],float(k[0]['snrPMaH2EG3b']); c['pma_snr']=f
            if f>3: why.append('PMa S/N %.1f'%f)
    if not why:
        w=[z for z in viz('B/wds/wds',pos,['WDS','Comp','sep1','sep2','mag2']) if min([float(z[s]) for s in('sep1','sep2') if z.get(s)] or [99])<5]
        if w: why.append('WDS %s" '%w[0]['sep2'])
        if viz('B/sb9/main',pos,['Seq','Sp1']): why.append('SB9')
        e=viz('J/MNRAS/389/869',pos,['mHR','N','Conf']) ; m=[z for z in e if (z.get('N') or '1').isdigit() and int(z.get('N') or 1)>1]
        if m: why.append('E&T08 N=%s'%m[0]['N'])
        g=[z for z in viz('B/gcvs/gcvs_cat',pos,['GCVS','VarType']) if z.get('VarType','').startswith('E')]
        if g: why.append('GCVS '+g[0]['VarType'])
    log.append((c['phot_g_mean_mag'],nm or i,sp,c['ntr'],'; '.join(why) or 'KEEP')); print(*log[-1],sep=' | ',flush=True)
    if not why: c.update(name=nm,sp=sp,hip=h,dr3_ruwe=x[i]['ruwe']); keep.append(c)
json.dump(keep,open('controls.json','w')); print('kept',len(keep),'after examining',len(log),'; last |dG| = %.3f'%abs(float(keep[-1]['phot_g_mean_mag'])-5.93))
