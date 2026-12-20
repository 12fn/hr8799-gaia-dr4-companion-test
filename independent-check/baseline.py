"""Stand-alone astrometry and PMA accounting, using DR3 as an optional plane anchor."""
import numpy as np
from scipy.optimize import least_squares
from known import integrate,grav,project,predict
from measurements import ccd,transits,T0,fit
from model import H, DEFAULT, PLX

def reconstruct(group='ZU',jac=True):
    # Extra conditional test: infer the missing geometry using ONLY the DR3
    # prediction line (not the DR4 anomaly or any observed residual).
    mass,track=integrate(group,1.47,jac)
    def objective(x):
        i,o,epoch=x
        r=track(np.array([H,2016])-epoch)
        p=PLX*project(i,o)
        acc=p@grav(mass,r[-1,:,:2])[0]
        an=p@(r[-1,0,2:]-(r[-1,0,:2]-r[0,0,:2])/(2016-H))
        return np.r_[an-[-.218,-.300],10*(acc-[-.0314,-.0017])]
    res=least_squares(objective,[25.,60.,1999.],bounds=([0.,0.,1990.],[90.,180.,2010.]))
    i,o,t=res.x
    print(group,'DR3-anchored',res.x,'mismatch (last two x10)',res.fun)
    return dict(DEFAULT,group=group,jac=jac,inc=i,node=o,epoch=t)
def diagnose(kw):
    t,A,y,s,ag=ccd()
    cat=fit(A[:,:5],y,ag)[0]
    base=np.array([108.509,-49.683])
    anomaly=cat[2:4]-base
    q,v,g=predict(np.r_[T0+t,H,T0],**kw)
    sec=(q[-1]-q[-2])/(T0-H)
    true=v[-1]-sec
    c=fit(A[:,:5],np.sum(A[:,:2]*q[:-2],axis=1),ag)[0]
    cat_an=c[2:4]-(c[:2]-q[-2])/(T0-H)
    print(kw,'positions H,G',q[-2:].ravel(),'vG',v[-1],'gG',g,'secant',sec)
    print('instant',true,'remaining',anomaly-true,'using PMA input',[-.265,-.287]-true)
    print('5p response',cat_an,'remaining',anomaly-cat_an,'using PMA input',[-.265,-.287]-cat_an)
if __name__=='__main__':
    t,A,y,s,ag=ccd()
    print('all CCD',len(t),'span',t.min()+T0,t.max()+T0)
    cat,err,chi=fit(A[:,:5],y,ag)
    print('five parameter',cat,'err',err,'q',chi,'PMA',cat[2:4]-[108.509,-49.683])
    for cut in [None,0,1]:
        t,A,y,d=transits('agis',.07,cut=cut)
        print('cut',cut,'N',len(y),'median err',np.median(d))
        for n in [5,7]:
            print(n,fit(A[:,:n],y,d))
    print('quoted-input test',np.array([-.265,-.287])-[-.245,-.283],np.hypot([.024,.018],[.031,.035]))
    print('using only long and planet errors',np.hypot([.023,.017],[.031,.035]))
    for kw in [DEFAULT,dict(DEFAULT,jac=False),dict(DEFAULT,group='GM',inc=26.55,node=62.),reconstruct(),reconstruct('GM')]:
        diagnose(kw)
