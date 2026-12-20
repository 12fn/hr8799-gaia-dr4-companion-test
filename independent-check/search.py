"""Sobol global multi-start with continuous refinement, plus independent scipy DE."""
import ctypes as ct
from pathlib import Path
from time import time
import numpy as np
from scipy.stats import qmc
from scipy.optimize import fmin_l_bfgs_b
from model import Model,MS,PLX,G,MJ,PI,bounds
_lib=ct.CDLL(str(Path('profile.so').resolve()))
_calc=_lib.profile
_d=ct.POINTER(ct.c_double)
_calc.argtypes=[_d,ct.c_int]+[ct.c_double]*5+[_d,_d]
_calc.restype=ct.c_double
def ptr(a):
    return a.ctypes.data_as(_d)
class Fast:
    def __init__(self,model,m):
        self.model=model
        self.data=np.ascontiguousarray(np.column_stack((model.t,model.s/model.sigma,model.c/model.sigma,model.Wy,model.Q)))
        self.args=(ptr(self.data),len(self.data),*(int(model.use_sec)/model.B/model.sigma[-2:]),G*(MS+m*MJ),-PLX*m*MJ/(MS+m*MJ),float(model.endpoint))
        self.p=np.empty(9)
        self.g=np.empty(9)
        self.pg=(ptr(self.p),ptr(self.g))
    def calc(self,p):
        self.p[:]=p
        q=_calc(*self.args,*self.pg)
        return q,self.g.copy()
    def local(self,start,ein=0.,inc=None,node=None,abox=(2.,3.),pbox=(435.,507.)):
        # Optimize M and mean longitude instead of M and omega
        b=[abox,(0,.2),(None,None),(None,None),(-1,1),(None,None),pbox,(0.,ein),(None,None)]
        fixed={4:None if inc is None else np.cos(np.radians(inc)),5:None if node is None else np.radians(node)}
        if not ein:fixed.update({7:0.,8:0.})
        if self.args[-2]==0.:fixed.update(dict(enumerate([2.,0.,0.,0.,0.,0.])))
        scale=np.array([.14,.58,2.4,.39,.42,.55,26.,.4,1.])
        x=np.array(start,dtype=float)
        x[3]+=x[2]
        for k,v in fixed.items():
            if v is not None:b[k]=(v,v)
        bb=[tuple(u/scale[j] if u is not None else None for u in pair) for j,pair in enumerate(b)]
        def obj(vec):
            self.p[:]=vec*scale
            self.p[3]-=self.p[2]
            q=_calc(*self.args,*self.pg)
            self.g[2]-=self.g[3]
            return q,self.g*scale
        result,q,info=fmin_l_bfgs_b(obj,x/scale,bounds=bb,factr=1.e4,pgtol=1.e-6,maxiter=220)
        x=result*scale
        x[3]-=x[2]
        x[[2,3,5,8]]%=2*PI
        return np.r_[q,x]
def starts(n,ein,seed):
    u=qmc.Sobol(9,scramble=True,seed=seed).random_base2(int(np.ceil(np.log2(n))))[:n]
    x=u*np.array([1.,.2,2*PI,2*PI,2,2*PI,72,ein,2*PI])+np.array([2.,0,0,0,-1,0,435,0,0])
    return x
def solve(mod,m,n=128,ein=0.,inc=None,node=None,seed=444,extras=(),abox=(2.,3.),pbox=(435.,507.)):
    fast=Fast(mod,m)
    x=starts(n,ein,seed)
    if ein: x[::3,7]=ein
    x[::4,0]=2.
    x[1::4,0]=3.
    x[::2,1]=.2
    x[::3,4]=0.
    x[:,0]=abox[0]+(x[:,0]-2)*(abox[1]-abox[0])
    x[:,6]=pbox[0]+(x[:,6]-435)*(pbox[1]-pbox[0])/72
    if len(extras):x=np.vstack((x,extras))
    sols=np.array([fast.local(v,ein,inc,node,abox,pbox) for v in x])
    return sols[sols[:,0].argsort()]
def validate(mod,ein=.95):
    for m in [0,10]:
        f=Fast(mod,m)
        err=0.
        for v in starts(19,ein,6451):
            q,g=f.calc(v)
            compare=mod.details(m,v)['q']
            assert abs(compare-q)<1.e-7, (q,compare)
            delta=np.diag([1.e-6]*6+[1.e-5,1.e-6,1.e-6])
            gnum=(mod.chi(m,v+delta)-mod.chi(m,v-delta))/(2*np.diag(delta))
            err=max(err,np.max(np.abs(g-gnum)/(np.abs(g)+1)))
        print('max scaled gradient error',err)
        assert err<1.e-4
if __name__=='__main__':
    for b in ['secant','free']:
        mod=Model(base=b,weights='agis')
        validate(mod)
        for e in [0.,.2,.95,.999]:
            t=time()
            null=solve(mod,0,8 if not e else 128,e)[0]
            for i,o in [(None,None),(25,60)]:
                sols=solve(mod,10,256,e,i,o)
                print(b,e,i,'null',null[0], 'pen',sols[0,0]-null[0],'min',np.round(sols[0,1:],5),'hits',np.sum(sols[:,0]<sols[0,0]+.001),'time',time()-t)
