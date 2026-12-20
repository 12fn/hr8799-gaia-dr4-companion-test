"""Reconstruct a five-parameter solution and inspect per-transit reductions."""
import csv
import numpy as np
from pathlib import Path

T0 = 2017.5
YEAR=365.25
def read_data():
    result=[]
    with open('data/gaia_dr4_epoch_astrometry_hr8799.csv') as f:
        for row in csv.DictReader(f):
            use=np.array([v.strip()=='true' for v in row['used_by_agis_al'].strip('()').split(',')])
            if not use.any(): continue
            def col(k):
                return np.fromstring(row[k].strip('()'),sep=',')[use]
            t=(col('obs_time_tcb')+float(row['obs_time_bary_corr']))/(YEAR*86400e9)-7.5
            th=np.radians(col('scan_pos_angle'))
            s,c=np.sin(th),np.cos(th)
            p=float(row['parallax_factor_al'])
            y=col('centroid_pos_al')
            err=col('centroid_pos_error_al')
            excess=float(row['agis_source_excess_noise'])
            agerr=np.hypot(err,excess)
            A=np.column_stack((s,c,t*s,t*c,np.full_like(s,p),.5*t*t*s,.5*t*t*c))
            result.append((t,A,y,err,agerr,(int(row['transit_id'])>>15)&3))
    return sorted(result,key=lambda row:row[0].mean())
def fit(A,y,sig):
    x=A/np.asarray(sig).reshape(-1,1)
    sol,_,_,_=np.linalg.lstsq(x,y/sig,rcond=None)
    r=(y-A@sol)/sig
    return sol,np.sqrt(np.diag(np.linalg.inv(x.T@x))),r@r
def ccd():
    rows=read_data()
    return [np.concatenate(q) for q in list(zip(*rows))[:5]]
def transits(weights='agis',floor=0.,add=1.,cut=None):
    rows=[]
    for t,A,y,err,agerr,fov in read_data():
        if cut is not None and fov!=cut: continue
        sd={'agis':agerr,'formal':err,'mean':np.ones_like(err)}[weights]
        w=sd**-2
        sig=np.hypot(floor,add/np.sqrt(w.sum()))
        w/=w.sum()
        rows.append((t@w,A.T@w,y@w,sig))
    return tuple(map(np.asarray,zip(*rows)))
if __name__=='__main__':
    t,A,y,err,agerr=ccd()
    print('CCDs',len(t),'years',t.min()+T0,t.max()+T0)
    print('AGIS',fit(A[:,:5],y,agerr))
    for w in ['agis','formal','mean']:
        t,A,y,sig=transits(w)
        print('transits',len(t),'weights',w,'median sig',np.median(sig))
        for floor,add in [(0,1),(.05,1),(.07,1),(.08,1),(.08412672,0),(.1,0)]:
            d=np.hypot(floor,add*sig)
            s,er,q=fit(A,y,d)
            print(floor,add,'q %.4f'%q, 'acc',s[-2:],er[-2:], 'rescaled',er[-2:]*np.sqrt(q/(len(t)-7)))
