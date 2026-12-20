import numpy as np,json,recon,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, dr4_fit as d
from engine import *
plt.rcParams.update({'font.size':9,'axes.edgecolor':'#666666','text.color':'#191919','axes.labelcolor':'#191919','xtick.color':'#666666','ytick.color':'#666666','pdf.fonttype':42})
L=json.load(open('limits2.json')); g=lambda q,k:np.array([(r['a'],r[k]) for r in L if r['model']==q and r[k]]).T; B,O='#257de0','#f47230'
f,(p,q)=plt.subplots(1,2,figsize=(9.4,3.9),gridspec_kw=dict(wspace=.26,width_ratios=[1.08,1]))
p.contourf(10**recon.LA[0],10**recon.LM[:,0],recon.L,levels=[.5,2.5,4.5,6.5],colors=['#e4e4e4','#c4c4c4','#9c9c9c'])
p.add_patch(plt.Rectangle((2,10),1,5,fill=False,ec='#191919',lw=1.2))
p.plot(*g('five','m25'),color=B,lw=2); p.plot(*g('both','m25'),color=O,lw=2); p.plot(*g('both','m100'),color=O,lw=2,ls=(0,(4,2)))
p.set(xscale='log',yscale='log',xlim=(1.55,6),ylim=(1.5,250),xlabel='Semi-major axis (au)',ylabel='Companion mass (Jupiter masses)'); p.set_xticks([2,3,4,5,6],['2','3','4','5','6']); p.set_yticks([2,5,10,20,50,100],['2','5','10','20','50','100']); p.minorticks_off()
h=[plt.Rectangle((0,0),1,1,fc='#c4c4c4'),plt.Rectangle((0,0),1,1,fill=False,ec='#191919',lw=1.2),plt.Line2D([],[],color=B,lw=2),plt.Line2D([],[],color=O,lw=2),plt.Line2D([],[],color=O,lw=2,ls=(0,(4,2)))]
p.legend(h,['DR3 posterior (1, 2, 3$\\sigma$ bands)','region tested','largest mass DR4 allows','with Gaia 471-day signal and drift','same, errors doubled'],frameon=False,fontsize=7.5,loc='upper left',bbox_to_anchor=(0,1.0)); p.set_title('a. Coplanar companions, $e\\leq0.2$',fontsize=9,loc='left')
y=d.w-d.al(*d.outer(d.t)); st=Star(d.t,d.S,d.C,d.pf,y,d.s,.066); a0,P=size(2.28,11.46,1.47,d.PLX); b=st.prof(P,a0,.2,True,full=True); V=ti(b[3],CO,CI); r=st.y/st.W; s=a0*(st.cols(P,b[1],b[2])@V)/st.W
q.axhline(0,color='#c4c4c4',lw=1); q.plot(d.t,s,'D',ms=5,mfc='none',mec=O,mew=1.3,label='11.5 M$_{Jup}$ at 2.28 au, lowest-penalty orbit found'); q.errorbar(d.t,r,yerr=1/st.W,fmt='o',ms=4.5,color=B,ecolor=B,elinewidth=.8,mec='white',mew=.6,label='DR4 epochs, planets b-e removed')
q.set(xlabel='Year',ylabel='Along-scan residual (mas)',ylim=(-1,1.15),xlim=(d.t.min()-.1,d.t.max()+.1)); q.legend(frameon=False,fontsize=7.5,loc='upper left'); q.set_title('b. Residuals after the 5-parameter fit',fontsize=9,loc='left'); q.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(1)); q.xaxis.set_major_formatter('{x:.0f}')
for x in (p,q): x.spines[['top','right']].set_visible(False)
f.savefig('note/figure1.pdf',bbox_inches='tight'); f.savefig('note/figure1.png',dpi=130,bbox_inches='tight'); print('penalty',round(b[0],1)); print({m:[max(r[k] for r in L if r['model']==m and 2<=r['a']<=3.01) for k in ('m25','m100')] for m in ('five','drift','both')})
