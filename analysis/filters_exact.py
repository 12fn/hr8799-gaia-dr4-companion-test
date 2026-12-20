"""Second round of PLAN-noise.md. Output: strengthen/filters_exact.json"""
import csv,json,numpy as np,dr4_fit as d,joint as J,flag_robust as fr
from multiprocessing import Pool
def load(sel,_):
    R=[]
    for r in csv.DictReader(open('papers/gaia_dr4_epoch_astrometry_hr8799.csv')):
        w,s,t,th=(np.array(fr.lst(r[k]),float) for k in('centroid_pos_al','centroid_pos_error_al','obs_time_tcb','scan_pos_angle')); u=np.array([z=='true' for z in fr.lst(r['used_by_agis_al'])]); f=np.array([int(z) for z in fr.lst(r['ccd_proc_flags'])]); g=np.array(fr.lst(r['gates']))
        u[0]=False; u&=np.isfinite(w)&np.isfinite(s); af1=np.arange(len(f))==1; sat=(f&832)==832
        if sel!='A':
            ok=np.isin(f,(0,8192))
            if sel=='S': ok|=(g=='4')&np.where(af1,np.isin(f,(9024,9040)),f==832)
            ok[0]=False; ok&=np.isfinite(w)&np.isfinite(s)
            if (ok&np.array([z=='true' for z in fr.lst(r['used_by_agis_al'])])).sum()<5: continue
            u&=ok
        if u.sum()<3: continue
        n=u.sum(); ww=1/s[u]**2; R.append((2010+(t[u].mean()*1e-9+float(r['obs_time_bary_corr'])*1e-9)/(86400*d.YR),np.radians(th[u].mean()),float(r['parallax_factor_al']),(w[u]*ww).sum()/ww.sum(),max(ww.sum()**-.5,np.std(w[u],ddof=1)/n**.5),n,int((sat&u).sum())))
    return np.array(sorted(R)).T
# index 0 is the sky mapper (gate 12) and is left out; AF1 is kept, as in the note
fr.load=load; fr.VAR.clear(); fr.VAR.update({v:(v,3) for v in 'ASO'}); fr.DATA.clear(); fr.DATA.update({v:fr.data(v) for v in 'ASO'})
MOD=dict(none=[(False,None)],drift=[(True,None)],inner=[(False,P) for P in J.PG],both=[(True,P) for P in J.PG]); ML=(3,4,5,6,7,8,9,10,12,15); AT=(2,2.05,2.1,2.3,2.5,2.7,2.9,3); MT=(5,6,7,8,9,10,12.5,15)
def lim(g,p):
    b=[i for i,x in enumerate(p) if x<=25]
    return f'<{g[0]}' if not b else f'>{g[-1]}' if b[-1]==len(g)-1 else round(float(np.interp(25,p[b[-1]:b[-1]+2],g[b[-1]:b[-1]+2])),1)
if __name__=='__main__':
    r=next(csv.DictReader(open('papers/gaia_dr4_epoch_astrometry_hr8799.csv'))); print('first transit gates',fr.lst(r['gates']),'flags',fr.lst(r['ccd_proc_flags']))
    K=[('box',0)]+[('mass',m) for m in ML]+[('tilt',(a,m)) for a in AT for m in MT]; jobs=[(v,a,P,*k) for v in 'ASO' for L in MOD.values() for a,P in L for k in K]
    with Pool(14) as p: R=p.map(fr.job,jobs,chunksize=2)
    out={}
    for v in 'ASO':
        q=fr.DATA[v]; o=out[v]=dict(transits=len(q['t']),has_2016_964=bool((abs(q['t']-2016.9637)<.002).any()),jitter=q['lab'])
        for n,L in MOD.items():
            Q=[r for r in R if r[0][0]==v and (r[0][1],r[0][2]) in L]; c0=min(r[1] for r in Q); pen=lambda kind,k:float(min(r[2] for r in Q if r[0][3]==kind and r[0][4]==k)-c0)
            pt=[min(pen('tilt',(a,m)) for a in AT) for m in MT]; o[n]=dict(chi2=round(c0,1),coplanar_penalty=round(pen('box',0),1),coplanar_limit=lim(ML,[pen('mass',m) for m in ML]),tilt_limit=lim(MT,pt),tilt={m:round(x,1) for m,x in zip(MT,pt)})
        print(v,o['transits'],'transits; has 2016.964:',o['has_2016_964'],'; noise',o['jitter'])
        for n in MOD: print('   ',n,json.dumps(o[n]),flush=True)
    json.dump(out,open('strengthen/filters_exact.json','w'),indent=1)
    # left-over Hipparcos-Gaia anomaly after planets b-e (pma.txt, DR4 5-parameter row), as a constant acceleration between mid-baseline and 2017.5
    dt=2017.5-(1991.25+2016)/2; 
    for c,x,e1,e2 in (('RA',-.020,.024,.031),('Dec',-.004,.018,.035)): print('constant drift from 25-yr baseline',c,'%.4f +- %.4f mas/yr^2'%(x/dt,np.hypot(e1,e2)/dt))
