from model import *
def relax(mod):
 Q=mod.Q
 u=np.linspace(435,507,30)
 B=mod.inner(u)/mod.sigma[:,None];B-=Q@(Q.T@B)
 W=np.linalg.qr(B)[0]
 m=10
 for a in [2,2.01,2.05,2.1,2.25,2.5,2.75,3.]:
    e,M=np.meshgrid(np.arange(0,0.201,.025),np.arange(0,2*PI,.1));e=e.flatten()[:,None];M=M.flatten()[:,None]
    X,Y=coords(np.sqrt(G*(MS+m*MJ)/a**3)*mod.t+M,e)
    k=-PLX*m*MJ*a/(MS+m*MJ)
    O=np.stack((mod.proj(X,0*X),mod.proj(0*X,X),mod.proj(Y,0*Y),mod.proj(0*Y,Y)),axis=-1)*k/mod.sigma[:,None]
    O-=Q@(Q.T@O)
    O=np.concatenate([O,np.broadcast_to((mod.Wy-Q@(Q.T@mod.Wy))*1.8,O.shape[:2])[...,None]],axis=-1)
    Z=W[:,None].swapaxes(-1,-2)@O
    H=O.swapaxes(-1,-2)@O-Z.swapaxes(-1,-2)@Z
    v=np.linalg.eigvalsh(H)[...,0]
    p,j=np.unravel_index(v.argmin(),v.shape)
    print(a,v.min()*(1+1/1.8**2),e[j],M[j],u[p], 'coeff',np.linalg.norm(Z[p,j])/np.linalg.svd(B[p],compute_uv=False)[-1])
if __name__=='__main__':relax(Model(weights='agis'))
