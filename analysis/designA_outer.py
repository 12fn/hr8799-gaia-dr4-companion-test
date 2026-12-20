import numpy as np,dr4_fit as d
SM=dict(e=.6,d=.5,c=.6,b=.8)
def outer_draw(ms,rng):
    X=Y=0
    for k,(m,a,e,w,M) in d.OUT.items(): m2=max(.5,rng.normal(m,SM[k])); x,v=d.rel(a,e,np.radians(w),np.radians(M),2016.0,d.t,m); q=m2*d.MJ/ms; X=X-q*x; Y=Y-q*v
    return X,Y
