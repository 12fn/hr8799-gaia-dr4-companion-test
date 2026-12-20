"""Gaia DR4 epoch astrometry of HR 8799: what do the real epochs allow for (f1) the Gaia-DR3 companion of Lagrange+2026 and (f2) the JWST/AMI candidate of Nguyen+2026?
Model: w = 5 astrometric params + reflex(bcde, fixed, Zurlo+2022 Model 1 propagated, Lagrange+2026 Ext. Data Table 3) + inner companion(s).
Companions coplanar with bcde (i=26.873, Om=62.185) as Lagrange+2026 assume; a 'free inclination' circular fit is also given."""
import csv,json,sys,numpy as np
from itertools import product
PLX=24.452; MS=1.47; MJ=9.5458e-4; INC,OM=np.radians(26.8734271),np.radians(62.1852189); YR=365.25
P=lambda a,m=0: np.sqrt(a**3/(MS+m*MJ))
def kep(M,e):
    E=M+e*np.sin(M)
    for _ in range(50): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def rel(a,e,w,M0,t0,t,m=0,inc=INC,om=OM):
    "planet minus star, mas, (East,North)"
    E=kep(np.mod(M0+2*np.pi*(t-t0)/P(a,m)+np.pi,2*np.pi)-np.pi,e); x=a*(np.cos(E)-e); y=a*np.sqrt(1-e*e)*np.sin(E); u=x*np.cos(w)-y*np.sin(w); v=(x*np.sin(w)+y*np.cos(w))*np.cos(inc)
    return PLX*(u*np.sin(om)+v*np.cos(om)), PLX*(u*np.cos(om)-v*np.sin(om))
OUT=dict(e=(7.40609,16.01179,.14555,105.968,96.372),d=(9.18999,26.14907,.09270,24.117,123.113),c=(7.79612,42.60408,.02557,133.005,131.936),b=(5.80236,69.20613,.01729,207.008,157.180)) # epoch 2015.83/2016.0
def outer(t):
    X=Y=0
    for m,a,e,w,M in OUT.values(): x,y=rel(a,e,np.radians(w),np.radians(M),2016.0,t,m); q=m*MJ/MS; X=X-q*x; Y=Y-q*y
    return X,Y
lst=lambda s:[z.strip() for z in s.strip('()').split(',')]
def load(zero=2010.0):
    R=[]
    for r in csv.DictReader(open('papers/gaia_dr4_epoch_astrometry_hr8799.csv')):
        w=np.array(lst(r['centroid_pos_al']),float); s=np.array(lst(r['centroid_pos_error_al']),float); u=np.array([z=='true' for z in lst(r['used_by_agis_al'])]); t=np.array(lst(r['obs_time_tcb']),float); th=np.array(lst(r['scan_pos_angle']),float)
        u[0]=False; u&=np.isfinite(w)&np.isfinite(s)
        if u.sum()<3: continue
        n=u.sum(); med=np.median(w[u]); ww=1/(s[u]**2); R.append((zero+(t[u].mean()*1e-9+float(r['obs_time_bary_corr'])*1e-9)/(86400*YR),np.radians(th[u].mean()),float(r['parallax_factor_al']),(w[u]*ww).sum()/ww.sum(),max(ww.sum()**-.5,np.std(w[u],ddof=1)/n**.5),n))
    return np.array(sorted(R)).T
t,th,pf,w,s,n=load(); T=t-2017.5; S,C=np.sin(th),np.cos(th)
base=np.c_[S,C,S*T,C*T,pf]; acc=np.c_[S*T**2/2,C*T**2/2]
def fit(A,y,j):
    W=1/np.sqrt(s**2+j**2); U=A*W[:,None]; N=np.linalg.inv(U.T@U); p=N@(U.T@(y*W)); r=y-A@p; return p,N,((r*W)**2).sum()+2*np.log(1/W).sum(),r,((r*W)**2).sum()
def jit(A,y):
    g=np.linspace(0,.6,301); return g[int(np.argmin([fit(A,y,k)[2] for k in g]))]
al=lambda X,Y:X*S+Y*C
if __name__=='__main__':
    print('== convention check: bcde predicted at 2023.589 vs WITP positions in Nguyen+2026 Table 2 (mas E,N)')
    for k,o in zip('bcde',((1635.41,532.42),(-288.59,909.70),(-606.14,-345.32),(-231.65,325.88))):
        m,a,e,wv,M=OUT[k]; x,y=rel(a,e,np.radians(wv),np.radians(M),2016.0,np.array(2023.589),m); print('  ',k,'model (%.0f, %.0f) observed %s'%(x,y,o))
    print('== epochs: %d transits, %.3f to %.3f; median transit error %.3f mas'%(len(t),t.min(),t.max(),np.median(s)))
    j=jit(base,w); p,N,_,r,c=fit(base,w,j); print('== 5-par fit, no planets: jitter %.3f, rms %.3f mas; par'%(j,r.std()),p.round(4)); print('   (position offsets near 0 confirm the time zero-point; DR4 published pm 108.244,-49.970 plx 24.454)')
    ox,oy=outer(t); y=w-al(ox,oy); j5=jit(base,y); p,N,L5,r,c=fit(base,y,j5); print('== bcde removed, 5 par: jitter %.3f, rms %.3f mas'%(j5,r.std())); r5=r
    ja=jit(np.c_[base,acc],y); p,N,La,r,c=fit(np.c_[base,acc],y,ja); print('   + free acceleration: (%.4f+-%.4f, %.4f+-%.4f) mas/yr2, jitter %.3f, d(-2lnL)=%.1f for 2 par'%(p[5],N[5,5]**.5,p[6],N[6,6]**.5,ja,L5-La))
    d3=t<2017.405; b3=base[d3]; W=1/np.sqrt(s[d3]**2); q=np.linalg.lstsq(b3*W[:,None],w[d3]*W,rcond=None)[0]; print('   DR3 time window only (%d transits), 5 par: rms %.3f mas'%(d3.sum(),(w[d3]-b3@q).std()))
    def circ(a,free,extra=None):
        ph=2*np.pi*t/P(a)
        if free: cols=np.c_[S*np.cos(ph),S*np.sin(ph),C*np.cos(ph),C*np.sin(ph)]
        else:
            X1,Y1=rel(a,0.,0.,0.,0.,t); X2,Y2=rel(a,0.,0.,np.pi/2,0.,t); cols=-np.c_[al(X1,Y1),al(X2,Y2)]*MJ/MS
        return cols
    print('== f1: coplanar circular companion; mass in MJup; with and without free acceleration')
    print('   a(au)  P(yr) | best m +- 1sig  m(3sig upper) d(-2lnL)| with acceleration: best m  m(3sig upper) d(-2lnL)')
    out=[]
    for a in (.8,1.0,1.2,1.347,1.5,1.75,2.0,2.28,2.5,2.72,3.09,3.33,3.6,4.0,4.5,5.0,5.5,6.0,6.76,7.5):
        row=[a,float(P(a))]
        for B,L0 in ((base,L5),(np.c_[base,acc],La)):
            A=np.c_[B,circ(a,False)]; jj=jit(A,y); p,N,L,r,c=fit(A,y,jj); v=p[-2:]; Q=N[-2:,-2:]; m=np.hypot(*v); u=v/m; sg=float((u@Q@u)**.5)
            g=np.linspace(0,400,4001); ang=np.linspace(0,2*np.pi,181); Qi=np.linalg.inv(Q); D=np.stack([g[:,None]*np.cos(ang)-v[0],g[:,None]*np.sin(ang)-v[1]],-1); ch=np.einsum('...i,ij,...j',D,Qi,D).min(1); row+=[m,sg,float(g[ch<11.83].max()),L0-L]
        out.append(row); print('   %5.2f %6.2f | %6.2f +- %5.2f  %6.1f  %6.1f | %6.2f  %6.1f  %6.1f'%(row[0],row[1],row[2],row[3],row[4],row[5],row[6],row[8],row[9]))
    json.dump(out,open('dr4_mass_limits.json','w'))
    print('== f1 eccentric: best achievable misfit of Lagrange+2026 masses, coplanar, e 0-0.4, any periastron/phase, jitter fixed at 5-par value, free acceleration allowed')
    B=np.c_[base,acc]; p0=fit(B,y,j5); wi=1/np.sqrt(s**2+j5**2); Bq,_=np.linalg.qr(B*wi[:,None]); z=lambda v:(lambda q:q-Bq@(Bq.T@q))(v*wi); y0=z(y); c0=(y0**2).sum(); print('   chi2 without f1 %.1f (dof %d)'%(c0,len(t)-7))
    for m,lo,hi in ((10,2,3.3),(11.46,2,3.3),(14,2,3.4),(5,2,3.3),(7,3.3,5),(10,3.3,5),(10,5,6)):
        bst=(1e9,)
        for a in np.arange(lo,hi+1e-6,.05):
            for e,wv,M in product((0,.1,.2,.3,.4),np.arange(0,360,20),np.arange(0,360,15)):
                if e==0 and wv>0: continue
                x,v=rel(a,e,np.radians(wv),np.radians(M),2017.5,t,m); k=((y0+z(al(x,v)*m*MJ/MS))**2).sum(); bst=min(bst,(k,round(a,2),e,wv,M))
        print('   m=%.2f, a %.1f-%.1f: best chi2 %.1f, excess over no-f1 = %+.1f  at (a,e,w,M)=%s'%(m,lo,hi,bst[0],bst[0]-c0,bst[1:]))
    print('== f2: JWST candidate on a coplanar circular orbit through its measured position (E,N)=(-15.0+-19.3, 149.0+-22.8) mas on 2023-08-03')
    rng=np.random.default_rng(0); ph=np.linspace(0,2*np.pi,3601); rows=[]
    for k in range(400):
        e0,n0=(-15.,149.) if k==0 else (rng.normal(-15,19.3),rng.normal(149,22.8)); X,Y=rel(1.,0.,0.,ph,0.,np.array(0.)); pa=np.arctan2(e0,n0); i=int(np.argmin(abs(np.angle(np.exp(1j*(np.arctan2(X,Y)-pa)))))); a=np.hypot(e0,n0)/np.hypot(X[i],Y[i])
        if not 3<a<12: continue
        x,v=rel(a,0.,0.,ph[i],2023.589,t); col=-al(x,v)*MJ/MS
        res=[]
        for B in (base,np.c_[base,circ(1.347,False)]):
            A=np.c_[B,col]; jj=jit(A,y) if k<1 else j5; p,N,L,r,c=fit(A,y,jj); res+=[p[-1],N[-1,-1]**.5]
        rows.append([a]+res)
        if k==0: print('   nominal: deprojected a=%.2f au, P=%.1f yr: m=%.2f+-%.2f MJup (no inner companion); %.2f+-%.2f with the DR4 1.35-au companion'%(a,P(a),*res))
    rows=np.array(rows); u=rows[:,1]+2*rows[:,2]; u2=rows[:,3]+2*rows[:,4]
    print('   over the position error (%d draws): a 16-50-84%% = %s au; m = %s; m+2sig 50/84/97.5%% = %s; with inner companion m = %s, m+2sig = %s'%(len(rows),np.percentile(rows[:,0],[16,50,84]).round(2),np.percentile(rows[:,1],[16,50,84]).round(2),np.percentile(u,[50,84,97.5]).round(2),np.percentile(rows[:,3],[16,50,84]).round(2),np.percentile(u2,[50,84,97.5]).round(2)))
