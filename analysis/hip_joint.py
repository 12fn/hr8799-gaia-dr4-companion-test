"""DR4 epochs fitted jointly with the Hipparcos-Gaia long-baseline proper motion. Output: strengthen/hip_joint.json
Two extra rows per axis: (proper motion at 2017.5) - (acceleration)*(2017.5-2004.375) = long-baseline motion after planets b-e, error 0.039 mas/yr (pma.txt: DR4 and b-e prediction errors in quadrature).
Assumes the drift is constant over 1991-2017; the companion's own mean motion over that baseline is set to zero, and its effect is checked by widening the error."""
import json,numpy as np,dr4_fit as d,joint as J,filters_exact as fe,flag_robust as fr
from multiprocessing import Pool
from engine import Star
DT=2017.5-(1991.25+2017.5)/2  # pma.py ends the baseline at DR4 (2017.5); an earlier version wrongly used the DR3 epoch (13.875 yr)
LEFT=(-.020,-.004)
def star(v,acc,P,sg=.039):
    q=fr.DATA[v]; W=1/q['s']; A=np.c_[q['S'],q['C'],q['S']*q['T'],q['C']*q['T'],q['pf']]; p=np.linalg.lstsq(A*W[:,None],q['y']*W,rcond=None)[0]
    o=np.zeros(2); t=np.r_[q['t'],2017.5,2017.5]; S=np.r_[q['S'],o]; C=np.r_[q['C'],o]; pf=np.r_[q['pf'],o]; y=np.r_[q['y'],p[2]-LEFT[0],p[3]-LEFT[1]]; s=Star(t,S,C,pf,y,np.r_[q['s'],sg,sg],0.); T=t-2017.5
    B=np.c_[S,C,S*T,C*T,pf]; B[-2:]=0; B[-2,2]=B[-1,3]=1
    if acc: a=np.c_[S*T**2/2,C*T**2/2]; a[-2,0]=a[-1,1]=-DT; B=np.c_[B,a]
    if P: ph=2*np.pi*T/P; B=np.c_[B,S*np.cos(ph),S*np.sin(ph),C*np.cos(ph),C*np.sin(ph)]
    s.B=B; s.Q,_=np.linalg.qr(B*s.W[:,None]); s.set(y); return s
fr.star=star
def job(x):
    sg=x[0]; fr.star=lambda v,a,P:star(v,a,P,sg); r=fr.job(x[1:]); return sg,r
if __name__=='__main__':
    MOD={k:fe.MOD[k] for k in('drift','both')}; K=[('box',0)]+[('mass',m) for m in fe.ML]+[('tilt',(a,m)) for a in fe.AT for m in fe.MT]; out={}
    jobs=[(sg,v,a,P,*k) for sg in(.039,.078) for v in 'ASO' for L in MOD.values() for a,P in L for k in K]
    with Pool(14) as p: R=p.map(job,jobs,chunksize=2)
    for sg in(.039,.078):
        for v in 'ASO':
            for n,L in MOD.items():
                Q=[r for g,r in R if g==sg and r[0][0]==v and (r[0][1],r[0][2]) in L]; c0=min(r[1] for r in Q); pen=lambda kind,k:float(min(r[2] for r in Q if r[0][3]==kind and r[0][4]==k)-c0); pt=[min(pen('tilt',(a,m)) for a in fe.AT) for m in fe.MT]
                o=out[f'{sg} {v} {n}']=dict(chi2=round(c0,1),coplanar_penalty=round(pen('box',0),1),coplanar_limit=fe.lim(fe.ML,[pen('mass',m) for m in fe.ML]),tilt_limit=fe.lim(fe.MT,pt),tilt={m:round(x,1) for m,x in zip(fe.MT,pt)}); print(sg,v,n,json.dumps(o),flush=True)
    json.dump(out,open('strengthen/hip_joint.json','w'),indent=1)
