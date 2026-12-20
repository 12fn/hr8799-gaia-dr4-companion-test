"""Check of ATTACK.md with our own code: does the result rest on one transit? Same box (2-3 au, 10-15 MJ, e<=0.2, coplanar), same penalty.
Leave out each transit in turn, then the halves; jitter kept at 0.066 and also refitted. Three models as in joint2.py."""
import sys,json,numpy as np,dr4_fit as d,joint as J
from multiprocessing import Pool
from engine import Star
T=J.T; PG=J.PG
def star(keep,acc,P,jit):
    s=Star(d.t[keep],d.S[keep],d.C[keep],d.pf[keep],J.y[keep],d.s[keep],jit); B=s.B
    if acc: B=np.c_[B,J.ACC[keep]]
    if P: B=np.c_[B,J.circ(P)[keep]]
    s.B=B; s.Q,_=np.linalg.qr(B*s.W[:,None]); s.set(J.y[keep]); return s
def jitter(keep):
    g=np.linspace(0,.3,301); A=d.base[keep]; y=J.y[keep]; L=[]
    for j in g: W=1/np.sqrt(d.s[keep]**2+j*j); q=np.linalg.lstsq(A*W[:,None],y*W,rcond=None)[0]; L.append((((y-A@q)*W)**2).sum()-2*np.log(W).sum())
    return float(g[int(np.argmin(L))])
def job(a):
    name,idx,jit=a; keep=np.ones(len(d.t),bool); keep[:]=True
    keep=np.array(idx,bool); out={}
    for model,(acc,Ps) in dict(five=(False,[None]),drift=(True,[None]),both=(True,list(PG))).items():
        S=[star(keep,acc,P,jit) for P in Ps]; c0=min(s.c0 for s in S); c1=min(J.boxmin(s)[0] for s in S); out[model]=round(c1-c0,2)
    return name,int(keep.sum()),round(jit,3),out
if __name__=='__main__':
    n=len(d.t); full=np.ones(n,bool); jobs=[('all',full,.066)]
    for i in range(n): k=full.copy(); k[i]=False; jobs.append((f'without {d.t[i]:.3f}',k,.066))
    i=int(np.argmin(abs(d.t-2016.964))); k=full.copy(); k[i]=False; jobs.append((f'without {d.t[i]:.3f}, noise refitted',k,jitter(k)))
    order=np.argsort(d.t); h=np.zeros(n,bool); h[order[:n//2]]=True
    jobs+=[('first half',h,.066),('second half',~h,.066),('even transits',np.arange(n)%2==0,.066),('odd transits',np.arange(n)%2==1,.066)]
    with Pool(12) as p: R=p.map(job,[(a,b.tolist(),c) for a,b,c in jobs],chunksize=1)
    json.dump(R,open('leave_out.json','w')); print('all',R[0])
    L=[r for r in R[1:n+1]]
    for m in('five','drift','both'): v=sorted((r[3][m],r[0]) for r in L); print(m,'lowest five when one transit is left out',v[:5],'median',v[len(v)//2][0])
    for r in R[n+1:]: print(r)
    print('transit nearest 2016.964:',d.t[i],'residual error mas',d.s[i],'CCDs',d.n[i],'jitter all',jitter(full))
