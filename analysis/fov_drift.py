"""Follow-ups chosen AFTER seeing flag_robust.py, so exploratory. (1) Fully separate split by Gaia's field of view. (2) The free acceleration: its size in DR4, and what the 25-year Hipparcos-Gaia baseline allows if it were constant."""
import csv,json,numpy as np,dr4_fit as d,joint as J,flag_robust as fr
from multiprocessing import Pool
def load(fov):
    R=[]
    for r in csv.DictReader(open('papers/gaia_dr4_epoch_astrometry_hr8799.csv')):
        if fov is not None and (int(r['transit_id'])>>15)&3!=fov: continue
        w,s,t,th=(np.array(fr.lst(r[k]),float) for k in('centroid_pos_al','centroid_pos_error_al','obs_time_tcb','scan_pos_angle')); u=np.array([z=='true' for z in fr.lst(r['used_by_agis_al'])]); u[0]=False; u&=np.isfinite(w)&np.isfinite(s)
        if u.sum()<3: continue
        n=u.sum(); ww=1/s[u]**2; R.append((2010+(t[u].mean()*1e-9+float(r['obs_time_bary_corr'])*1e-9)/(86400*d.YR),np.radians(th[u].mean()),float(r['parallax_factor_al']),(w[u]*ww).sum()/ww.sum(),max(ww.sum()**-.5,np.std(w[u],ddof=1)/n**.5),n,0))
    return np.array(sorted(R)).T
fr.load=lambda sel,mn:load({'P':0,'Q':1,'A':None}[sel]); fr.VAR.clear(); fr.VAR.update(P=('P',3),Q=('Q',3),A=('A',3)); fr.DATA.clear(); fr.DATA.update({v:fr.data(v) for v in fr.VAR})
MOD=dict(five=[(False,None)],drift=[(True,None)],inner=[(False,P) for P in J.PG],both=[(True,P) for P in J.PG]); ML=(3,4,5,6,7,8,9,10,12,15)
if __name__=='__main__':
    jobs=[(v,a,P,*k) for v in fr.VAR for L in MOD.values() for a,P in L for k in [('box',0)]+[('mass',m) for m in ML]]
    with Pool(14) as p: R=p.map(fr.job,jobs,chunksize=2)
    for v,nm in dict(P='preceding field only (almost no saturation)',Q='following field only (mostly saturated)',A='both fields').items():
        print(nm,len(fr.DATA[v]['t']),'transits, noise',fr.DATA[v]['lab'])
        for name,L in MOD.items():
            Q=[r for r in R if r[0][0]==v and (r[0][1],r[0][2]) in L]; c0=min(r[1] for r in Q); pm=[min(r[2] for r in Q if r[0][3]=='mass' and r[0][4]==m)-c0 for m in ML]; b=[m for m,x in zip(ML,pm) if x<=25]
            lim='<3' if not b else '>15' if b[-1]==15 else round(float(np.interp(25,[pm[ML.index(b[-1])],pm[ML.index(b[-1])+1]],[b[-1],ML[ML.index(b[-1])+1]])),1); print('   ',name,'chi2 %.1f penalty %.1f (errors doubled %.1f) mass limit %s'%(c0,min(r[2] for r in Q if r[0][3]=='box')-c0,(min(r[2] for r in Q if r[0][3]=='box')-c0)/4,lim))
    q=fr.DATA['A']; W=1/q['s']; base=np.c_[q['S'],q['C'],q['S']*q['T'],q['C']*q['T'],q['pf'],q['S']*q['T']**2/2,q['C']*q['T']**2/2]
    for lab,Ps in (('without inner signal',[None]),('with inner signal',list(J.PG))):
        best=None
        for P in Ps:
            A=base if P is None else np.c_[base,q['S']*np.cos(2*np.pi*q['T']/P),q['S']*np.sin(2*np.pi*q['T']/P),q['C']*np.cos(2*np.pi*q['T']/P),q['C']*np.sin(2*np.pi*q['T']/P)]
            U=A*W[:,None]; N=np.linalg.inv(U.T@U); x=N@(U.T@(q['y']*W)); c=(((q['y']-A@x)*W)**2).sum()
            if best is None or c<best[0]: best=(c,x[5:7],np.sqrt(np.diag(N))[5:7],N[5:7,5:7])
        a=best[1]; print('acceleration',lab,'(RA, Dec) mas/yr^2',np.round(a,4),'+-',np.round(best[2],4),'chi2 for 2 parameters %.1f'%(a@np.linalg.solve(best[3],a)))
