"""Processing flags of every HR 8799 transit, and what the filter of Gaia's original orbit run (as described in DR4 documentation 11.1.3) would keep."""
import csv,numpy as np,collections
def lst(x): return [z.strip().strip('"') for z in x.strip('{}[]()"').split(',')]
R=list(csv.DictReader(open('papers/gaia_dr4_epoch_astrometry_hr8799.csv'))); out=[]; tot=collections.Counter(); rej=0
for r in R:
    t=np.array([float(z) for z in lst(r['obs_time_tcb']) if z not in('','null','NaN')]); yr=None
    f=[int(z) if z not in('','null') else None for z in lst(r['ccd_proc_flags'])]; g=lst(r['gates']); u=[z=='true' for z in lst(r['used_by_agis_al'])]; s=lst(r['centroid_pos_error_al'])
    bad=[g[k]=='4' and ((k==0 and f[k] in(9024,9040)) or (k>0 and f[k]==832)) for k in range(len(f))]
    keep=sum(a and not b for a,b in zip(u,bad)); out.append((np.median(t),len(f),sum(u),sum(bad),keep,f,g,u,s,r['g_class'])); tot.update((k==0,x,y) for k,(x,y) in enumerate(zip(f,g)))
print('columns sample:',out[0]); print('(is AF1, flag, gate): count'); [print(k,v) for k,v in tot.most_common()]
for o in sorted(out,key=lambda o:o[0]): print(round(o[0],4),'ccds',o[1],'used',o[2],'rejected by original filter',o[3],'left',o[4],'DROPPED' if o[4]<5 else '',collections.Counter(o[5]).most_common(3),set(o[6]))
