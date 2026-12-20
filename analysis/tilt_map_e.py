"""Map of tilted companions that survive the DR4 epochs: for each mass, distance and sky orientation, the smallest penalty over phase, periastron and 0.2<=e<=0.6 (companion to tilt_map.py).
Weakest model of the note (free acceleration plus a free 435-507 d circular orbit), star 1.47 Msun, noise 0.066 mas. Output: strengthen/tilted_orbits_e02_06.csv
Star elements: w, Omega (0-180 deg), i as fitted to the STAR's reflex orbit; M0 at 2017.5. The companion has w+180 with the same Omega, or equally w with Omega+180: astrometry alone cannot tell these apart, so both are listed as tilts I1 and I2 to planets b-e."""
import numpy as np,dr4_fit as d,joint as J,csv
from multiprocessing import Pool
from scipy.optimize import minimize
from engine import size,ti,feat,CO,CI
from leave_out import star
FULL=np.ones(len(d.t),bool); MM=(5,6,7,8,9,10,11.5,12.5); AA=(2,2.05,2.1,2.2,2.3,2.4,2.5,2.6,2.7,2.8,2.9,2.95,3); ES=(.2,.3,.4,.5,.6)
NO,NC,NW=24,21,24; OG=np.arange(NO)*np.pi/NO; CG=np.linspace(-1,1,NC); WG=np.arange(NW)*2*np.pi/NW
o,c,w=[g.ravel() for g in np.meshgrid(OG,CG,WG,indexing='ij')]; V=ti(w,o,c); F=feat(V)
def grid(x):
    P=x; s=star(FULL,True,P,.066); R=np.empty((len(AA),len(MM),NO*NC,4),np.float32)
    for i,a in enumerate(AA):
        for j,m in enumerate(MM):
            a0,Q=size(a,m,1.47,d.PLX); E,M,H,g=s.grid(Q,ES); X=a0*a0*(H@F.T)-2*a0*(g@V.T.astype(np.float32)); k=X.argmin(0); v=X[k,np.arange(len(k))].reshape(NO*NC,NW); q=v.argmin(1); z=np.arange(NO*NC); kk=k.reshape(NO*NC,NW)[z,q]; R[i,j]=np.c_[s.c0+v[z,q],E[kk],M[kk],WG[q]]
    return P,s.c0,R
def polish(x):
    i,j,k,P,p0,c0=x; s=star(FULL,True,P,.066); a0,Q=size(AA[i],MM[j],1.47,d.PLX); O,C=OG[k//NC],CG[k%NC]
    def f(p): e=float(np.clip(abs(p[0]),.2,.6)); r=s.y-a0*s.cols(Q,e,p[1])@ti(p[2],O,C); return float(r@r)
    x0=np.array(p0,float); sx=np.vstack([x0]+[x0+np.array([.05,.1,.1])*(np.arange(3)==n) for n in range(3)]); r=minimize(f,x0,method='Nelder-Mead',options=dict(initial_simplex=sx,maxiter=500,xatol=1e-3,fatol=1e-2)); return i,j,k,P,r.fun-c0,float(np.clip(abs(r.x[0]),.2,.6)),r.x[1]%(2*np.pi),r.x[2]%(2*np.pi),Q
def tilt(ci,O): return np.degrees(np.arccos(np.clip(ci*CI+np.sqrt(1-ci*ci)*np.sqrt(1-CI*CI)*np.cos(O-CO),-1,1)))
if __name__=='__main__':
    with Pool(14) as p:
        G=p.map(grid,list(J.PG),chunksize=1); c0=min(g[1] for g in G); X=np.stack([g[2] for g in G]); b=X[...,0].argmin(0); jobs=[]
        for i in range(len(AA)):
            for j in range(len(MM)):
                for k in range(NO*NC):
                    q=b[i,j,k]
                    if X[q,i,j,k,0]-c0<=45: jobs.append((i,j,k,G[q][0],tuple(X[q,i,j,k,1:]),c0))
        print('cells',X[0,...,0].size,'to refine',len(jobs),'best chi2 without companion',round(c0,2),flush=True); R=p.map(polish,jobs,chunksize=20)
    R=[r for r in R if r[4]<=25]
    with open('strengthen/tilted_orbits_e02_06.csv','w') as fh:
        W=csv.writer(fh); W.writerow('mass_mjup a_au period_yr e M0_deg_2017.5 w_star_deg Omega_deg inc_deg penalty inner_signal_period_d I1_deg I2_deg'.split())
        for i,j,k,P,pen,e,M0,w0,Q in R: O,C=OG[k//NC],CG[k%NC]; W.writerow([MM[j],AA[i],round(Q,5),round(e,4),round(np.degrees(M0),2),round(np.degrees(w0),2),round(np.degrees(O),2),round(np.degrees(np.arccos(C)),3),round(pen,2),round(P*365.25),round(tilt(C,O),2),round(tilt(C,O+np.pi),2)])
    print('mass: surviving cells of',len(AA)*NO*NC,'| smallest penalty | tilt to planets b-e: min, quartiles, max over both node choices | cells with some tilt below 20, below 39, in 39-141 only')
    for j,m in enumerate(MM):
        S=[r for r in R if r[1]==j]
        if not S: print(m,0); continue
        I=np.array([[tilt(CG[r[2]%NC],OG[r[2]//NC]+h) for h in(0,np.pi)] for r in S]); print(m,len(S),round(min(r[4] for r in S),1),np.round(np.percentile(I,[0,25,50,75,100]),0),int((I.min(1)<20).sum()),int((I.min(1)<39.2).sum()),int(((I>39.2)&(I<140.8)).all(1).sum()),'a:',sorted({AA[r[0]] for r in S}))
