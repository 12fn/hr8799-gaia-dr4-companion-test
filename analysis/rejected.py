"""Were the observations that DR4 did not use hiding a signal? Every AF observation, used or not, against the fitted 5-parameter + planets b-e model."""
import csv,numpy as np,dr4_fit as d
from starlib import lst
y=d.w-d.al(*d.outer(d.t)); p=d.fit(d.base,y,.066)[0]; U=[];N=[]; drop=[]; tot=0
for r in csv.DictReader(open('papers/gaia_dr4_epoch_astrometry_hr8799.csv')):
    w,t,th=[np.array([float(z) if z not in('','null','NaN','nan') else np.nan for z in lst(r[k])]) for k in ('centroid_pos_al','obs_time_tcb','scan_pos_angle')]; u=np.array([z=='true' for z in lst(r['used_by_agis_al'])]); w,t,th,u=w[1:],t[1:],th[1:],u[1:]; ok=np.isfinite(w)&np.isfinite(t); w,t,th,u=w[ok],t[ok],th[ok],u[ok]; tot+=1
    if len(w)==0: drop.append(('no data',)); continue
    T=2010+(t+float(r['obs_time_bary_corr']))*1e-9/(86400*365.25); S,C=np.sin(np.radians(th)),np.cos(np.radians(th)); x,v=d.outer(T); m=np.c_[S,C,S*(T-2017.5),C*(T-2017.5),np.full(len(T),float(r['parallax_factor_al']))]@p+x*S+v*C; e=w-m; U+=list(e[u]); N+=list(e[~u])
    if u.sum()<3: drop.append((round(T.mean(),3),int(u.sum()),len(u),round(float(np.median(e)),2)))
U,N=np.array(U),np.array(N); print('transits %d; used CCD observations %d, scatter %.3f mas; unused %d'%(tot,len(U),U.std(),len(N)),'; unused residuals (mas):',np.sort(N).round(2).tolist()[:60]); print('transits not in my fit (time, used CCDs, CCDs, median residual):',drop)
