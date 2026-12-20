import json,numpy as np
from starlib import *
from engine import ti,CO,CI
import dr4_fit as D
fs=np.arange(1/5.,1/2.3,.004); H=[(None,'HR 8799 itself (bcde removed)')]+[(c,c['name']) for c in json.load(open('controls.json'))]; fa=0;rec=tot=0; J=[];out=[]
print('star | G | transits | DR3 RUWE | 5-par jitter, rms (mas) | best circular signal P 2.3-5 yr: chi2 gain, size, P | 0.41 mas injected: recovered within 2 sigma of 20, median size')
for c,nm in H:
    s=S5('papers/gaia_dr4_epoch_astrometry_hr8799.csv' if c is None else 'epochs/%s.csv'%c['source_id']); y=s.w if c else s.w-D.al(*D.outer(D.t)); j=s.jit(s.B,y); _,_,_,r0,c0=s.fit(s.B,y,j)
    def scan(y,fr):
        b=None
        for q in fr:
            A=np.c_[s.B,s.orb(1/q,0.,2017.5)]; p,N,_,_,ch=s.fit(A,y,j)
            if b is None or ch<b[0]: b=(ch,1/q,a0of(p[5:]),a0err(p[5:],N[5:,5:]))
        return b
    b=scan(y,fs); gain=c0-b[0]; fs2=np.arange(1/3.6,1/2.2,.004); k=0; sz=[]
    for ph in np.arange(20)*2*np.pi/20:
        V=ti(ph,CO,CI)*.41; z=y+s.orb(2.83,0.,2017.5)@V; q=scan(z,fs2); sz.append(q[2]); k+=abs(q[2]-.41)<2*q[3]
    false=gain>25 and b[2]>.25
    if c: fa+=false;rec+=k;tot+=20;J.append(j)
    out.append(dict(name=nm,G=float(c['phot_g_mean_mag']) if c else 5.93,j=float(j),rms=float(r0.std()),gain=float(gain),a0=float(b[2]),P=float(b[1])))
    print('%s | %s | %d | %s | %.3f, %.3f | %.1f, %.3f, %.2f %s| %d, %.3f'%(nm,c['phot_g_mean_mag'][:5] if c else '5.93',len(s.t),c['dr3_ruwe'][:5] if c else '1.474',j,r0.std(),gain,b[2],b[1],'FALSE SIGNAL ' if false else '',k,np.median(sz)),flush=True)
print('false signals by the fixed rule: %d of %d | injected signal recovered within 2 sigma: %d of %d | control jitter median %.3f, range %.3f-%.3f mas'%(fa,len(H)-1,rec,tot,np.median(J),min(J),max(J))); json.dump(out,open('controls_result.json','w'))
