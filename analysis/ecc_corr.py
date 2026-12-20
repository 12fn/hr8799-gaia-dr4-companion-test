"""Third round of PLAN-noise.md. Output: strengthen/ecc_corr.json"""
import json,numpy as np,dr4_fit as d,filters_exact as fe,flag_robust as fr,hip_joint as hj
from multiprocessing import Pool
from engine import Star,size
JIT=.066
class CStar(Star):
    "whitens with a full covariance; Star multiplies by s.W, so the rotation is applied here"
    def __init__(s,t,S,C,pf,w,cov,B,tref=2017.5):
        s.t,s.S,s.C,s.tref=t,S,C,tref; s.K=np.linalg.inv(np.linalg.cholesky(cov)); s.B=B; s.Q,_=np.linalg.qr(s.K@B); s.set(w)
    def z(s,v): v=s.K@v; return v-s.Q@(s.Q.T@v)
def star(hip,P,tau):
    b=hj.star('A',True,P,.039); n=len(b.t)-2; y=np.r_[fr.DATA['A']['y'],YH]; v=1/b.W**2; cov=np.diag(v)
    if tau: e2=np.maximum(v[:n]-JIT**2,1e-8); D=np.abs(b.t[:n,None]-b.t[None,:n])*365.25; cov[:n,:n]=np.diag(e2)+JIT**2*np.exp(-D/tau)
    k=slice(None) if hip else slice(0,n); B=b.B[k]; s=CStar(b.t[k],b.S[k],b.C[k],None,y[k],cov[k,k],B); s.ld=float(np.linalg.slogdet(cov[:n,:n])[1]); return s
q=fr.DATA['A']; W=1/q['s']; A=np.c_[q['S'],q['C'],q['S']*q['T'],q['C']*q['T'],q['pf']]; p=np.linalg.lstsq(A*W[:,None],q['y']*W,rcond=None)[0]; YH=[p[2]-hj.LEFT[0],p[3]-hj.LEFT[1]]
AT=(2,2.1,2.3,2.5,2.7,2.9,3); MT=(5,6,7,8,10,12.5,15); CASES=[(0,.2),(0,.4),(0,.6),(.1,.2),(1,.2),(10,.2),(60,.2)]
def job(x):
    hip,P,tau,em,a=x; s=star(hip,P,tau); r=[]
    for m in MT: a0,Q=size(a,m,1.47,d.PLX); r.append((s.prof(Q,a0,em,True),s.prof(Q,a0,em,False,nstart=4)))
    return x,s.c0,s.ld,r
if __name__=='__main__':
    jobs=[(h,P,t,e,a) for h in(False,True) for _,P in fe.MOD['both'] for t,e in CASES for a in AT]
    s=star(True,fe.MOD['both'][0][1],0); b=hj.star('A',True,fe.MOD['both'][0][1],.039); print('check: same chi2 as hip_joint code %.4f %.4f'%(s.c0,b.c0),flush=True)
    with Pool(14) as p: R=p.map(job,jobs,chunksize=1)
    out={}
    for h in(False,True):
        for t,e in CASES:
            Q=[r for r in R if r[0][0]==h and r[0][2]==t and r[0][3]==e]; c0=min(r[1] for r in Q); g=lambda i,k:float(min(r[1]+r[3][i][k] for r in Q)-c0); co=[g(i,0) for i in range(len(MT))]; ti=[g(i,1) for i in range(len(MT))]
            o=out[f'hip={h} tau={t} e<={e}']=dict(m2lnL=round(c0+Q[0][2],1),coplanar=dict(zip(MT,np.round(co,1).tolist())),coplanar_limit=fe.lim(MT,co),tilt=dict(zip(MT,np.round(ti,1).tolist())),tilt_limit=fe.lim(MT,ti)); print('Hipparcos' if h else 'free drift','tau',t,'d, e <=',e,json.dumps(o),flush=True)
    json.dump(out,open('strengthen/ecc_corr.json','w'),indent=1)
