"""Conservative covering check for every orientation, 10-15 MJ, circular inner orbit.
Uses a singular value relaxation; see REFEREE.md. Float64, not interval arithmetic.
"""
import numpy as np
from model import MS,MJ,PLX,G,YEAR,PI,coords
from limits import config
from time import time

def projected(mod, Q, X,Y):
    raw=np.stack([mod.proj(X,X*0),mod.proj(X*0,X),mod.proj(Y,Y*0),mod.proj(Y*0,Y)],axis=-1)
    raw/=mod.sigma[:,None]
    return raw-Q@(Q.T@raw)
def eig2(M):
    return np.sqrt((M[:,0]+M[:,2]+np.hypot(M[:,0]-M[:,2],2*M[:,1]))/2)
def weightmoments(mod):
    """If the change in the orbit-plane vector is bounded by u + v*|t|,
    bound change as an operator on the vectorized 2x2 coefficient matrix.
    Accumulate symmetric entries EE, EN, NN; use triangle inequality at endpoints."""
    s,c=mod.s[:-2],mod.c[:-2]
    t=np.abs(mod.t[:-2])
    h=np.stack((s*s,s*c,c*c),axis=1)/mod.sigma[:-2,None]**2
    A=np.stack([np.ones_like(t),2*t,t*t])@h
    if mod.use_sec:
        d=np.abs(mod.t[-2:]).sum()
        A+=np.outer([4,4*d,d*d],np.array([mod.sigma[-2]**-2,0.,mod.sigma[-1]**-2])/mod.B**2)
    return A
def bound(mod,nbins=128,threshold=80.0,rho=1.8):
    assert mod.use_sec
    st=time()
    # Weight y as the fifth column. Its coefficient is -1/rho.
    # At least one unit of squared norm in the other four coefficients.
    Q=mod.Q
    y=rho*(mod.Wy-Q@(Q.T@mod.Wy))
    target=np.sqrt(threshold/(1+rho**-2))
    A=weightmoments(mod)
    lo,hi=2*PI*YEAR/np.array([507.,435.])
    dn=(hi-lo)/(2*nbins)
    n=lo+dn*(1+2*np.arange(nbins))
    B=projected(mod,Q,np.cos(n[:,None]*mod.t),np.sin(n[:,None]*mod.t))
    W=np.linalg.qr(B)[0].swapaxes(-1,-2)
    sb=np.linalg.svd(B,compute_uv=False)[:,-1]
    db=eig2(A[2:])*dn
    eps=db/sb
    assert np.max(eps)<1
    angle=np.sqrt(1-eps**2)
    mu=G*(MS+10*MJ)
    k=PLX*10*MJ/(MS+10*MJ)
    # At the same mean motion, m>=10 only increases the reflex amplitude.
    amin=2*((MS+10*MJ)/(MS+15*MJ))**(1/3)
    cells=np.array([[amin,0.,-PI,3.,.2,PI]])
    total=0; remaining=1.
    # vectorized loops over coarse (a,e,M) cells and inner frequency slabs
    print('target chi2',threshold,'amin',amin,'db',db,'min sb',sb.min(),'max angle sine',eps.max())
    for depth in range(50):
        split=[]
        for ix in range(0,len(cells),384):
            v=cells[ix:ix+384]
            total+=len(v)
            L,U=v[:,:3],v[:,3:]
            cen=(L+U)/2
            a,e,M=cen.T
            da,de,dM=((U-L)/2).T
            am,em=U[:,:2].T
            b=np.sqrt(1-em*em)
            N=np.sqrt(mu/a**3)
            an=(np.sqrt(mu/L[:,0]**3)-N)/(1-em)
            en=(1/(1-em)+em/b)*de
            mn=(em/(1-em)+1-b)*dM
            du=k*(da+am*(en+mn))
            dv=k*am*an
            do=eig2(np.column_stack((du**2,du*dv,dv**2))@A)
            # Translation -e and a right factor R(-M) are immaterial at centers.
            X,Y=coords(N[:,None]*mod.t+M[:,None],e[:,None])
            O=projected(mod,Q,X,Y)*(k*a)[:,None,None]
            O=np.concatenate((O,np.broadcast_to(y,O.shape[:2])[...,None]),axis=-1)
            T=O.swapaxes(-1,-2)@O
            # Avoid expensive tests for cells that already fail near P=507
            ids=np.arange(len(v))
            for j,j2 in [(0,1),(1,nbins)]:
                if not len(ids):break
                Z=W[None,j:j2]@O[ids,None]
                H=T[ids,None]-Z.swapaxes(-1,-2)@Z
                # ||B^+ O|| <= ||W^T O||_F / sb
                f2=np.sum(Z*Z,axis=(-1,-2))
                required=((target+do[ids,None]+eps[j:j2]*np.sqrt(f2))/angle[j:j2])**2
                # Cholesky pivots for H - required*I
                diag=np.arange(5)
                H[:,:,diag,diag]-=required[:,:,None]+1.e-6
                ok=np.ones(H.shape[:2],dtype=bool)
                for z in range(5):
                    d=H[:,:,z,z]
                    ok&=d>1.e-7
                    if z<4:
                        c=H[:,:,z+1:,z]
                        H[:,:,z+1:,z+1:]-=(c[:,:,:,None]*c[:,:,None,:])/np.where(d>1.e-7,d,1.)[:,:,None,None]
                ids=ids[~ok.all(axis=1)]
            if len(ids):
                axis=np.stack((da+am*an*1.6,am*en,am*mn),axis=1)[ids].argmax(axis=1)
                rr=np.arange(len(ids))
                l,r=v[ids].copy(),v[ids].copy()
                l[rr,axis+3]=r[rr,axis]=cen[ids,axis]
                split.extend((l,r))
        remaining=sum(len(a) for a in split)*2.**(-depth-1)
        print(depth,len(cells),'remaining fraction %.7g'%remaining,'elapsed %.2f'%(time()-st),flush=True)
        if not split:
            print('COVERED. Outer cells checked',total)
            return
        cells=np.vstack(split)
        if len(cells)>2000000:break
    raise RuntimeError('coverage incomplete')
if __name__=='__main__':
    bound(config('DR4'))
