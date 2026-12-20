"""Variants of PLAN-noise.md. Output: strengthen/flag_robust.json"""
import csv,json,sys,numpy as np,dr4_fit as d,joint as J
from multiprocessing import Pool
from engine import Star,size
def lst(x): return [z.strip().strip('"') for z in x.strip('{}[]()"').split(',')]
def load(sel,minccd):
    R=[]
    for r in csv.DictReader(open('papers/gaia_dr4_epoch_astrometry_hr8799.csv')):
        w,s,t,th=(np.array(lst(r[k]),float) for k in('centroid_pos_al','centroid_pos_error_al','obs_time_tcb','scan_pos_angle')); u=np.array([z=='true' for z in lst(r['used_by_agis_al'])]); f=np.array([int(z) for z in lst(r['ccd_proc_flags'])]); g=np.array(lst(r['gates']))
        u[0]=False; u&=np.isfinite(w)&np.isfinite(s); sat=(f&832)==832; sat[0]=False; ns=int((sat&u).sum())
        if sel=='B': u&=~((f==832)&(g=='4'))
        if sel=='C': u&=~sat
        if u.sum()<max(3,minccd) or (sel=='E' and ns<3): continue
        n=u.sum(); ww=1/s[u]**2; R.append((2010+(t[u].mean()*1e-9+float(r['obs_time_bary_corr'])*1e-9)/(86400*d.YR),np.radians(th[u].mean()),float(r['parallax_factor_al']),(w[u]*ww).sum()/ww.sum(),max(ww.sum()**-.5,np.std(w[u],ddof=1)/n**.5),n,ns))
    return np.array(sorted(R)).T
VAR=dict(A=('A',3),B=('B',5),C=('C',3),E=('E',3),F=('A',3),G=('A',3))
def data(v):
    t,th,pf,w,s,n,ns=load(*VAR[v]); S,C=np.sin(th),np.cos(th); X,Y=d.outer(t); y=w-(X*S+Y*C); T=t-2017.5; A=np.c_[S,C,S*T,C*T,pf]; grp=ns>=3; g=np.linspace(0,.4,201)
    if v=='G': A=np.c_[A,grp]
    def L(j): W=1/np.sqrt(s*s+j*j); q=np.linalg.lstsq(A*W[:,None],y*W,rcond=None)[0]; r=(y-A@q)*W; return float(r@r-2*np.log(W).sum())
    if v=='F':
        from itertools import product
        h=np.linspace(0,.3,61); b=min(product(h,h),key=lambda p:L(np.where(grp,p[1],p[0]))); j=np.where(grp,b[1],b[0]); lab=[float(x) for x in b]
    else: k=float(g[int(np.argmin([L(x) for x in g]))]); j=np.full(len(t),k); lab=k
    return dict(t=t,S=S,C=C,T=T,pf=pf,y=y,s=np.sqrt(s*s+j*j),grp=grp,off=v=='G',lab=lab)
DATA={v:data(v) for v in VAR}
def star(v,acc,P):
    q=DATA[v]; s=Star(q['t'],q['S'],q['C'],q['pf'],q['y'],q['s'],0.); B=s.B
    if q['off']: B=np.c_[B,q['grp']]
    if acc: B=np.c_[B,q['S']*q['T']**2/2,q['C']*q['T']**2/2]
    if P: ph=2*np.pi*q['T']/P; B=np.c_[B,q['S']*np.cos(ph),q['S']*np.sin(ph),q['C']*np.cos(ph),q['C']*np.sin(ph)]
    s.B=B; s.Q,_=np.linalg.qr(B*s.W[:,None]); s.set(q['y']); return s
MOD=dict(five=[(False,None)],drift=[(True,None)],both=[(True,P) for P in J.PG]); ML=(2,3,4,5,6,7,8,9,10,12,15); AT=(2,2.05,2.1,2.3,2.5,2.7,2.9,3); MT=(8,10,12.5,15)
def job(x):
    v,acc,P,kind,k=x; s=star(v,acc,P)
    if kind=='box': return x,s.c0,J.boxmin(s)[0]
    if kind=='mass': return x,s.c0,J.boxmin(s,M=(k,k))[0]
    a,m=k; a0,Q=size(a,m,1.47,d.PLX); return x,s.c0,s.c0+s.prof(Q,a0,.2,False,nstart=4)
if __name__=='__main__':
    K=[('box',0)]+[('mass',m) for m in ML]+[('tilt',(a,m)) for a in AT for m in MT]; jobs=[(v,acc,P,*k) for v in VAR for L in MOD.values() for acc,P in L for k in K]
    jobs=[j for j in jobs if not(j[3]=='tilt' and not(j[1] and j[2]))]; print(len(jobs),'jobs',flush=True)
    with Pool(14) as p: R=p.map(job,jobs,chunksize=2)
    out={}
    for v in VAR:
        q=DATA[v]; o=dict(transits=len(q['t']),heavily_flagged=int(q['grp'].sum()),jitter=q['lab'],span=[round(float(q['t'].min()),3),round(float(q['t'].max()),3)])
        for name,L in MOD.items():
            Q=[r for r in R if r[0][0]==v and (r[0][1],r[0][2]) in L]; c0=min(r[1] for r in Q); pen=lambda kind,k:min(r[2] for r in Q if r[0][3]==kind and r[0][4]==k)-c0
            pm=[pen('mass',m) for m in ML]; below=[m for m,x in zip(ML,pm) if x<=25]; lim=None
            if below and below[-1]<ML[-1]: i=ML.index(below[-1]); lim=round(float(np.interp(25,[pm[i],pm[i+1]],[ML[i],ML[i+1]])),1)
            o[name]=dict(chi2=round(c0,1),penalty=round(pen('box',0),1),mass_limit=lim if below else f'<{ML[0]}')
            if lim is None and below: o[name]['mass_limit']=f'>{ML[-1]}'
            if name=='both': o[name]['any_tilt']={m:round(min(pen('tilt',(a,m)) for a in AT),1) for m in MT}
        out[v]=o; print(v,json.dumps(o),flush=True)
    json.dump(out,open('strengthen/flag_robust.json','w'),indent=1)
