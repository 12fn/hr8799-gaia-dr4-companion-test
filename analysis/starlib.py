"""Same reduction as dr4_fit.load(), for any star's DR4 epoch CSV."""
import csv,numpy as np
from engine import kep
lst=lambda s:[z.strip() for z in s.strip('()').split(',')]; YR=365.25
def load(path):
    R=[]
    for r in csv.DictReader(open(path)):
        try: w=np.array(lst(r['centroid_pos_al']),float); s=np.array(lst(r['centroid_pos_error_al']),float); t=np.array(lst(r['obs_time_tcb']),float); th=np.array(lst(r['scan_pos_angle']),float)
        except ValueError: continue
        u=np.array([z=='true' for z in lst(r['used_by_agis_al'])]); u[0]=False; u&=np.isfinite(w)&np.isfinite(s)
        if u.sum()<3: continue
        n=u.sum(); ww=1/s[u]**2; R.append((2010+(t[u].mean()+float(r['obs_time_bary_corr']))*1e-9/(86400*YR),np.radians(th[u].mean()),float(r['parallax_factor_al']),(w[u]*ww).sum()/ww.sum(),max(ww.sum()**-.5,np.std(w[u],ddof=1)/n**.5),n))
    return np.array(sorted(R)).T
class S5:
    def __init__(s,path):
        s.t,th,s.pf,s.w,s.s,s.n=load(path); s.S,s.C=np.sin(th),np.cos(th); T=s.t-2017.5; s.B=np.c_[s.S,s.C,s.S*T,s.C*T,s.pf]
    def fit(s,A,y,j):
        W=1/np.sqrt(s.s**2+j*j); U=A*W[:,None]; N=np.linalg.pinv(U.T@U); p=N@(U.T@(y*W)); r=y-A@p; c=((r*W)**2).sum(); return p,N,c+2*np.log(1/W).sum(),r,c
    def jit(s,A,y): g=np.r_[np.linspace(0,.6,121),np.geomspace(.61,60,120)]; return g[int(np.argmin([s.fit(A,y,k)[2] for k in g]))]
    def orb(s,P,e,tp): E=kep(2*np.pi*(s.t-tp)/P,e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); return np.c_[s.C*X,s.S*X,s.C*Y,s.S*Y]
def a0of(c): u=(c@c)/2; v=c[0]*c[3]-c[1]*c[2]; return np.sqrt(u+np.sqrt(max(u*u-v*v,0)))
def a0err(c,N): h=np.array([(a0of(c+1e-5*np.eye(4)[i])-a0of(c))/1e-5 for i in range(4)]); return float((h@N@h)**.5)
def campbell(c):
    A,B,F,G=c; p=np.arctan2(B-F,A+G); m=np.arctan2(-B-F,A-G); w=(p+m)/2; a=a0of(c); d=A*G-B*F; return np.degrees(w)%180,np.degrees(np.arccos(np.clip(d/a**2,-1,1)))
