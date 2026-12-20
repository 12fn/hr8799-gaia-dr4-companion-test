from model import *
from multiprocessing import Pool
def test(args):
 base,w,f,add=args
 mod=Model(weights=w,floor=f,add=add,base=base)
 sol,er,q=fit(mod.X[:-2,:],mod.y[:-2],mod.sigma[:-2])
 null,p=de(mod,0)
 vals=[]
 for inc,node in [(None,None),(25,60),(155,60)]:
    v=[de(mod,10,i=inc,o=node,seed=k,nit=135) for k in range(4)]
    q1,p=min(v,key=lambda a:a[0])
    vals.append('%.2f,%.2f,%.3f,%.2f'%(q1-null,p[0],p[4],p[6]))
 return str(args)+' '+str(np.round(er[-2:],5))+' '+' '.join(vals)
if __name__=='__main__':
 with Pool(4) as pool:
    for log in pool.imap(test,[(b,w,f,a) for w,f,a in [('formal',.07,1),('formal',.075,1),('agis',.07,1),('agis',.08412672,0),('agis',0,1.75)] for b in ['secant','free']]):
        print(log,flush=True)
