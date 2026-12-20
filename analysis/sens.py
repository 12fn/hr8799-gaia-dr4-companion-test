"""Sensitivity to the reconstruction: random orbits for every variant, all draws and those that also reproduce the DR3 excess; then the 1%-weight cells."""
import re,json,numpy as np
src=open('dr3cons.py').read(); i=src.index("r,W=rs("); j=src.index("N=400000"); k=src.index("for cop,emax in"); exec(src[:i]+src[j:k].replace("a,m=recon.draw(N,'A',rng)","a,m=recon.draw(N,VAR,rng)").replace("N=400000; ","N=100000; ") if False else src[:i]); n=k_=None
kk=d.t<2017.405; n=kk.sum(); N=100000; t=d.t; ms=1.47
for VAR in 'ABCD':
    a,m=recon.draw(N,VAR,rng); a0,P=size(a,m,ms,d.PLX); exec(src[src.index('def sim('):src.index('for cop,emax in')])
    for cop,emax in ((True,.2),(False,.6)):
        D=[];R=[]
        for lo in range(0,N,20000):
            s,e=sim(lo,lo+20000,emax,cop); z=s*st.W[:,None]; z=z-st.Q@(st.Q.T@z); D.append((z*z).sum(0)-2*st.y@z); q,_=rs(s[kk],.066); R.append(np.sqrt((q*q).sum(0)/(n-5)))
        D=np.concatenate(D);R=np.concatenate(R);u=(R>.15)&(R<.45); L=a>3.3
        print('%s %s e<=%.1f: >25 %.2f%%, >100 %.2f%% | with DR3 excess: >25 %.3f%%, >100 %.2f%%, lowest %.0f | a>3.3 au part (%.0f%% of weight): >25 %.2f%%, >100 %.2f%%'%(VAR,'coplanar' if cop else 'any tilt',emax,100*(D>25).mean(),100*(D>100).mean(),100*(D[u]>25).mean(),100*(D[u]>100).mean(),D[u].min(),100*L.mean(),100*(D[L]>25).mean(),100*(D[L]>100).mean()),flush=True)
for f in ('designA_draws_1.json','designA_draws_2.json','designA_draws_3.json'):
    for lab,v in json.load(open(f)).items():
        if lab[0]!='A': continue
        a,m,r=(np.array(v[x]) for x in 'amR'); c=np.floor(np.log10(a)/.1)*1000+np.floor(np.log10(m)/.1); g=[(len(r[c==q])/len(r),(r[c==q]>25).mean(),10**(np.floor(q/1000)*.1+.05),np.median(m[c==q])) for q in np.unique(c) if (c==q).mean()>=.01]; w=min(g,key=lambda x:x[1]); print('%s | 0.1x0.1 dex cells with >=1%% weight: %d; cells fully above 25: %d; weakest cell %.1f%% at a~%.2f m~%.0f'%(lab,len(g),sum(x[1]==1 for x in g),100*w[1],w[2],w[3]))
