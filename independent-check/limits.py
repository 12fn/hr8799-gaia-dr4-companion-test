"""Profile mass crossings and inclinations. Run with the environment in reproduce.sh."""
from search import solve, Model, validate
from model import DEFAULT, PI
import numpy as np
from functools import lru_cache
from multiprocessing import Pool
from scipy.optimize import brentq
import csv

@lru_cache(None)
def config(tag):
    options=dict(weights='agis',floor=.07)
    options.update({
        'DR4':{},'hip':{'base':'hip'},'free':{'base':'free'},
        'quoted':{'observed':[-.020,-.004],'lever':13.875},
        'DR3':{'base':'dr3'},'twice':{'width':.078},'noorbit':{'base':'noorbit'},
        'formal':{'weights':'formal','floor':.075},'AGISonly':{'floor':0.},
        'equal':{'floor':.08412672,'add':0},'preceding':{'cut':0,'base':'free'},
        'following':{'cut':1,'base':'free'},'GM':{'known':dict(DEFAULT,group='GM',inc=26.55,node=62.)},
        'opposite':{'known':dict(DEFAULT,node=240.)},'largerfloor':{'floor':.080},
        'fixed':{'lever':13.875},'pma':{'observed':[-.020,-.004]},
        'prioronly':{'observed':[0.,0.],'base':'noorbit'},
        'calibrated':{'floor':.0726},
    }[tag])
    return Model(**options)
@lru_cache(None)
def zero(tag,ein):
    return solve(config(tag),0,512 if ein else 16,ein)[0]
def work(job):
    tag,ein,inc,node,n,seed=job
    mod=config(tag)
    null=zero(tag,ein)
    ns=96 if ein else 48
    calls={}
    def calc(m,count):
        ex=[]
        if calls:
            key=min(calls,key=lambda k:abs(k-m))
            vals=calls[key]
            idx=np.unique(vals[:,0].round(2),return_index=True)[1][:16]
            ex=vals[idx,1:]
        arr=solve(mod,m,count,ein,inc,node,seed=seed+len(calls)*17,extras=ex)
        if m in calls and calls[m][0,0]<arr[0,0]: arr=calls[m]
        calls[m]=arr
        return arr[0,0]-null[0]
    pen=calc(10.,n)
    ten=calls[10.]
    best=ten[0]
    # Check against a full, unprojected fit.
    assert abs(mod.details(10.,best[1:])['q']-best[0])<1.e-5
    hits=np.count_nonzero(ten[:,0]<ten[0,0]+1.e-4)
    if tag!='opposite':
        def f(m):
            return (calls[m][0,0]-null[0] if m in calls else calc(m,ns))-25.
        root=brentq(f,0.5,24.,xtol=.00025)
        for _ in range(4):
            val=calc(root,max(n//2,128))
            if abs(val-25.)<.02:break
            root=brentq(f,.5,24.,xtol=.00025)
        if abs(val-25.)>.03: raise RuntimeError((job,root,val))
        lim=calls[root][0,1:]
    else:root=val=np.nan;lim=np.full(9,np.nan)
    return [tag,ein,inc,node,null[0],best[0],pen,n,hits,root,val,*best[1:],*lim,*null[7:]]
def make_jobs():
    allangles=[(None,None),(25,60)]
    j=0
    for tag in ['DR4','free','quoted','DR3','twice','noorbit','formal','GM','fixed','pma','prioronly','equal','calibrated','AGISonly','largerfloor','preceding','following','opposite']:
        for e in ([0.,.2,.95,.999] if tag in ['DR4','free'] else [0.]):
            for i,o in ([(25,60)] if tag in ['preceding','following'] else allangles):
                n=1536 if tag in ['DR4','free','quoted'] else 256
                yield tag,e,i,o,n,30334+j
                j+=1
    for tag,ein in [('DR4',0.),('free',0.),('DR4',.999)]:
        for i in [0,25,45,60,75,80,85,90,95,100,105,120,135,155,180]:
            yield tag,ein,i,None,320,30334+j
            j+=1
if __name__=='__main__':
    names=['a','e','M','w','cos_i','node','Pdays','ein','Min']
    with Pool(4) as pool,open('limits.csv','w') as out:
        w=csv.writer(out)
        w.writerow(['model','ein_max','i_fixed_deg','node_fixed_deg','null','chi10','delta10','starts10','hits10','mass25','delta_at_limit']+names+['lim_'+k for k in names]+['null_'+k for k in names[-3:]])
        for v in pool.imap(work,make_jobs()):
            print(*v[:4],np.round(v[4:11],4),flush=True)
            w.writerow(v)
            out.flush()
