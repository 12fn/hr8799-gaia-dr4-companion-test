"""Profile-likelihood engine: smallest chi-squared penalty that a companion of given (a, m) can have, over ALL phases, periastra, e<=emax and orientations."""
import numpy as np
from scipy.optimize import minimize
MJ=9.5458e-4
def kep(M,e):
    M=np.mod(M+np.pi,2*np.pi)-np.pi; E=np.where(np.abs(M)>1e-12,M+e*np.sign(M)*.85,0.)
    for _ in range(60): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def ti(w,O,ci): return np.stack([np.cos(w)*np.cos(O)-np.sin(w)*np.sin(O)*ci,np.cos(w)*np.sin(O)+np.sin(w)*np.cos(O)*ci,-np.sin(w)*np.cos(O)-np.cos(w)*np.sin(O)*ci,-np.sin(w)*np.sin(O)+np.cos(w)*np.cos(O)*ci],-1) # A,B,F,G
EG=np.array([0,.05,.1,.15,.2,.3,.4,.5,.6,.7,.8,.9]); MG=np.arange(48)*2*np.pi/48
_w,_O,_c=[g.ravel() for g in np.meshgrid(np.arange(24)*np.pi/12,np.arange(12)*np.pi/12,np.linspace(-1,1,11),indexing='ij')]; OR=np.c_[_w,_O,_c]; VF=ti(_w,_O,_c)
CO,CI=np.radians(62.1852189),np.cos(np.radians(26.8734271)); wc=np.arange(72)*np.pi/36; ORC=np.c_[wc,0*wc+CO,0*wc+CI]; VC=ti(*ORC.T)
IU=np.triu_indices(4); feat=lambda V:(V[:,IU[0]]*V[:,IU[1]]*np.where(IU[0]==IU[1],1,2)).astype(np.float32)
FF,FC=feat(VF),feat(VC)
class Star:
    def __init__(s,t,S,C,pf,w,sig,jit,tref=2017.5):
        s.t,s.S,s.C,s.W,s.tref=t,S,C,1/np.sqrt(sig**2+jit**2),tref; T=t-tref; s.B=np.c_[S,C,S*T,C*T,pf]; s.Q,_=np.linalg.qr(s.B*s.W[:,None]); s.set(w)
    def z(s,v): v=(v.T*s.W).T; return v-s.Q@(s.Q.T@v)
    def set(s,w): s.y=s.z(w); s.c0=float(s.y@s.y)
    def cols(s,P,e,M0): E=kep(2*np.pi*(s.t-s.tref)/P+M0,e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); return s.z(np.c_[s.C*X,s.S*X,s.C*Y,s.S*Y])
    def grid(s,P,es):
        es=np.asarray(es); E,M=[g.ravel() for g in np.meshgrid(es,MG,indexing='ij')]; En=kep(2*np.pi*(s.t-s.tref)[:,None]/P+M,E); X=(np.cos(En)-E); Y=np.sqrt(1-E*E)*np.sin(En)
        Z=np.stack([s.C[:,None]*X,s.S[:,None]*X,s.C[:,None]*Y,s.S[:,None]*Y],-1); sh=Z.shape; Z=s.z(Z.reshape(len(s.t),-1)).reshape(sh); H=np.einsum('tka,tkb->kab',Z,Z); return E,M,H[:,IU[0],IU[1]].astype(np.float32),np.einsum('tka,t->ka',Z,s.y).astype(np.float32)
    def prof(s,P,a0,emax=.6,coplanar=False,polish=True,nstart=3,full=False):
        "min over orbit of chi2(with companion of photocentre size a0)-chi2(without); companion sign is absorbed by w+180"
        E,M,H,g=s.grid(P,EG[EG<=emax+1e-9]); V,F,O=(VC,FC,ORC) if coplanar else (VF,FF,OR); X=a0*a0*(H@F.T)-2*a0*(g@V.T.astype(np.float32)); k=np.argpartition(X.ravel(),40)[:40]; k=k[np.argsort(X.ravel()[k])]; i,j=np.unravel_index(k,X.shape); best=(float(X[i[0],j[0]]),E[i[0]],M[i[0]],*O[j[0]])
        if polish:
            def f(p):
                e=min(abs(p[0]),emax); v=ti(p[2],p[3],np.clip(p[4],-1,1)) if not coplanar else ti(p[2],CO,CI); r=s.y-a0*s.cols(P,e,p[1])@v; return float(r@r)-s.c0
            seen=[]
            for q in range(40):
                p0=np.array([E[i[q]],M[i[q]],*O[j[q]]]); key=(round(p0[0],1),round((p0[1]+p0[2])%6.283,0))
                if key in seen: continue
                seen.append(key); d=np.array([.05,.1,.1,.1,.1]); sx=np.vstack([p0]+[p0+d*(np.arange(5)==n)*(1 if not(n==4 and p0[4]>.9) else -1) for n in range(5)]); r=minimize(f,p0,method='Nelder-Mead',options=dict(initial_simplex=sx,maxiter=350,xatol=1e-3,fatol=.05))
                if r.fun<best[0]: best=(r.fun,min(abs(r.x[0]),emax),r.x[1],r.x[2],r.x[3],np.clip(r.x[4],-1,1))
                if len(seen)>=nstart: break
        return best if full else best[0]
def size(a,m,ms,plx): q=m*MJ/ms; return q/(1+q)*a*plx,np.sqrt(a**3/(ms+m*MJ))
