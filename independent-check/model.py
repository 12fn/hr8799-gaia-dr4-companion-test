"""Forward model in east, north. Angles of the test orbit belong to the companion."""
import numpy as np
from scipy.optimize import differential_evolution
from measurements import T0,YEAR,ccd,transits,fit
from known import G, MJ, predict
PI=np.pi
PLX=24.455
MS=1.47
H=1991.25
DEFAULT=dict(group='ZU',epoch=1998.83,inc=25.,node=60.,ms=MS,jac=True)
class Model:
    def __init__(self, weights='agis',floor=.07,add=1.,cut=None,base='secant',
                 width=.039,lever=None,known=DEFAULT,observed=None,pm=None,custom=None):
        self.base=base
        t,A,y,sig=transits(weights,floor,add,cut) if custom is None else custom
        self.nt=len(t)
        self.g=2016. if base=='dr3' else T0
        self.B=self.g-H
        self.L=T0-(self.g+H)/2 if lever is None else lever
        self.pm=np.array([108.509,-49.683] if base!='dr3' else [108.526,-49.675]) if pm is None else pm
        self.t=np.r_[t,H-T0,self.g-T0]
        self.s=np.r_[A[:,0],0.,0.]
        self.c=np.r_[A[:,1],0.,0.]
        self.X=np.vstack((A,np.zeros((2,7))))
        tied=(base!='free')
        self.X[-2:,2:4]=np.eye(2)*tied
        self.X[-2:,5:]=-self.L*np.eye(2)*tied
        self.endpoint=0. if base=='hip' else 1.
        if base=='hip': self.X[-2:,:2]=-np.eye(2)/self.B
        self.sigma=np.r_[sig,np.broadcast_to(width,(2,))]
        q,v,g=predict(self.t+T0,**known)
        # Shift origin, removing the known reflex's instantaneous velocity and the catalogue proper motion.
        cat=np.array([108.244,-49.970])
        self.q=q-q[-1]-(self.t[:,None]-self.t[-1])*v[-1]
        self.ref=cat-v[-1]
        self.anom=v[-1]-(q[-1]-q[-2])/self.B
        self.datum=self.pm-cat+self.anom if observed is None else -np.asarray(observed)
        self.y=np.r_[y-A[:,2:4]@cat-np.sum(A[:,:2]*self.q[:-2],axis=1),self.datum*tied]
        self.use_sec=base not in ('free','noorbit')
        self.WX=self.X/self.sigma[:,None]
        self.Wy=self.y/self.sigma
        self.Q=np.linalg.qr(self.WX)[0]
    def proj(self,east,north):
        out=east*self.s+north*self.c
        if self.use_sec:
            out[...,-2]=(self.endpoint*east[...,-1]-east[...,-2])/self.B
            out[...,-1]=(self.endpoint*north[...,-1]-north[...,-2])/self.B
        return out
    def inner(self,P,ei=0.,mi=0.):
        X,Y=coords(2*PI*YEAR/np.asarray(P)[...,None]*self.t+np.asarray(mi)[...,None],np.asarray(ei)[...,None])
        return np.stack([self.proj(X,0*X),self.proj(0*X,X),self.proj(Y,0*Y),self.proj(0*Y,Y)],axis=-1)
    def orbit(self,m,p):
        a,e,M,w,h,o=[v[...,None] for v in np.moveaxis(p[...,:6],-1,0)]
        X,Y=coords(np.sqrt(G*(MS+m*MJ)/a**3)*self.t+M,e)
        u=X*np.cos(w)-Y*np.sin(w)
        z=(X*np.sin(w)+Y*np.cos(w))*h
        k=-PLX*m*MJ*a/(MS+m*MJ)
        return self.proj(k*(u*np.sin(o)+z*np.cos(o)),k*(u*np.cos(o)-z*np.sin(o)))
    def chi(self,m,p):
        p=np.asarray(p)
        z=self.Wy-self.orbit(m,p)/self.sigma if m else self.Wy
        mat=self.inner(*np.moveaxis(p[...,6:],-1,0))/self.sigma[:,None]
        z=z-(z@self.Q)@self.Q.T
        mat=mat-self.Q@(self.Q.T@mat)
        mt=mat.swapaxes(-2,-1)
        b=np.linalg.solve(mt@mat,mt@z[...,None])
        r=z-(mat@b)[...,0]
        return np.sum(r*r,axis=-1)
    def details(self,m,p):
        cm=self.orbit(m,p) if m else 0.*self.y
        mat=self.inner(*np.asarray(p[6:]))
        D=np.column_stack((self.X,mat))
        pars,err,q=fit(D,self.y-cm,self.sigma)
        r=(self.y-cm-D@pars)/self.sigma
        return dict(q=q,par=pars,err=err,res=r,sec=cm[-2:],inner=(mat@pars[7:])[-2:])
def coords(M,e):
    E=M.copy()
    if np.any(e):
        E+=.85*e*np.sign(np.sin(M))
        for j in range(5 if np.max(e)<=.2 else 10):
            E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)
def bounds(ein=0,i=None,o=None):
    return [(2,3),(0,.2),(0,2*PI),(0,2*PI),(-1,1) if i is None else (np.cos(np.radians(i)),)*2,
             (0,2*PI) if o is None else (np.radians(o),)*2,(435,507)]+([(0,ein),(0,2*PI)] if ein else [])
def de(model,m=10,ein=0,i=None,o=None,seed=12,nit=220,pop=14):
    b=bounds(ein,i,o)
    if not m: b=[(0.,0.)]*6+b[6:]
    f=lambda p:model.chi(m,p.T)
    r=differential_evolution(f,b,vectorized=True,updating='deferred',seed=seed,popsize=pop,maxiter=nit,tol=1e-7)
    return r.fun,r.x
if __name__=='__main__':
    from time import time
    for base in ['secant','free']:
        model=Model(base=base,weights='formal')
        print(base,model.anom,model.datum)
        for e in (0.,.95):
            null,p=de(model,0,e)
            print('null',null,p)
            for i,o in [(None,None),(25,60)]:
                st=time()
                q,p=de(model,10,e,i,o)
                print('penalty',q-null,p,model.details(10,p)['q'],'time',time()-st)
