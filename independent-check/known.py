"""Propagate two tabulated four-planet element sets. No imports from the supplied library."""
import ast
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from measurements import T0,YEAR,ccd,fit
MJ=9.5458e-4
G=.01720209895**2*YEAR**2
def elements(group):
    for line in Path('data/bench_lib.py').read_text().splitlines():
        if line.startswith(group+'='):
            return np.array(ast.literal_eval(line.split('=',1)[1])).T
    raise KeyError(group)
def eccentric(M,e):
    E=M.copy()
    for k in range(7):
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def project(inc,node):
    """Columns are projected node unit vector and projected transverse unit vector, EN rows."""
    i,o=np.radians([inc,node])
    return np.array([[np.sin(o),np.cos(o)*np.cos(i)],[np.cos(o),-np.sin(o)*np.cos(i)]])
def initial(group,ms,jac):
    m,a,e,w,M=elements(group)
    mass=np.r_[ms,m*MJ]
    w,M=np.radians([w,M])
    E=eccentric(M,e)
    n=np.sqrt(G*(np.cumsum(mass)[1:] if jac else ms+m*MJ)/a**3)
    z=a*(np.cos(E)-e+1j*np.sqrt(1-e*e)*np.sin(E))*np.exp(1j*w)
    v=a*n*(-np.sin(E)+1j*np.sqrt(1-e*e)*np.cos(E))*np.exp(1j*w)/(1-e*np.cos(E))
    r=np.zeros((5,4))
    r[1:]=np.array([z.real,z.imag,v.real,v.imag]).T
    if jac:
        for j in range(1,5):
            r[j]+=mass[:j]@r[:j]/sum(mass[:j])
    r-=mass@r/mass.sum()
    return mass,r
def grav(mass,r):
    x=r[None,:,:]-r[:,None,:]
    d2=(x*x).sum(axis=2)+np.eye(len(mass))
    return G*((mass*d2**(-1.5))[:,:,None]*x).sum(axis=1)
def integrate(group='GM',ms=1.47,jac=True):
    mass,r=initial(group,ms,jac)
    def rhs(t,z):
        r=z.reshape(-1,4)
        return np.c_[r[:,2:],grav(mass,r[:,:2])].ravel()
    pair=[solve_ivp(rhs,(0,end),r.ravel(),method='DOP853',rtol=2e-12,atol=1e-13,dense_output=True).sol for end in [-40,40]]
    def track(dt):
        dt=np.atleast_1d(dt)
        states=np.empty((len(dt),5,4))
        for j,mask in enumerate([dt<0,dt>=0]):
            if mask.any():
                states[mask]=pair[j](dt[mask]).T.reshape(-1,5,4)
        return states
    return mass,track
def predict(epochs, group='GM',ms=1.47,jac=True,epoch=1998.83,inc=26.55,node=62.0,plx=24.455):
    mass,track=integrate(group,ms,jac)
    r=track(np.array(epochs)-epoch)
    p=project(inc,node)*plx
    return r[:,0,:2]@p.T,r[:,0,2:]@p.T,grav(mass,r[-1,:,:2])[0]@p.T
def check(**kw):
    t,A,y,s,ag=ccd()
    q,v,g=predict(np.r_[T0+t,1991.25,2016,T0],**kw)
    orbit=np.sum(A[:,:2]*q[:-3],axis=1)
    sol=fit(A[:,:5],orbit,ag)[0]
    print(kw,'acc',g,'vel',v[-1],'anomaly',v[-1]-(q[-1]-q[-3])/26.25,'fit anomaly',sol[2:4]-(sol[:2]-q[-3])/26.25, 'dr3',v[-2]-(q[-2]-q[-3])/24.75)
if __name__=='__main__':
    for group in ('GM','ZU'):
        for jac in (False,True):
            for ms in (1.47,1.52):
                check(group=group,jac=jac,ms=ms)
