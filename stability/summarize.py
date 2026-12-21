"""Aggregate only determinate outcomes. Do not promote a censored trajectory to a survivor."""
from pathlib import Path
from collections import Counter, defaultdict
import statistics as stats
import math, csv
ROOT=Path('results')
def read(path):
    with open(path) as f:return list(csv.DictReader(f))
def emit(name,records):
    path=ROOT/(name+'.csv')
    tmp=path.with_suffix('.csv.new')
    with tmp.open('w') as f:
        w=csv.DictWriter(f,fieldnames=records[0].keys())
        w.writeheader()
        w.writerows(records)
    assert tmp.stat().st_size<5000000
    tmp.replace(path)
def grid_info():
    return [(int(j),float(r['mass_mjup']),float(r['a_au'])) for j,r in enumerate(read('tilted_orbits.csv'),1)]
GRID=grid_info()
MASSES=sorted({m for j,m,a in GRID if m>=8})
LABELS=('C','I1','I2')
OUT=('broken','strained','intact')
def node(r):return 'C' if r['group']=='C' else 'I'+r['node']
def table(headers,rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']+
                     ['| '+' | '.join(map(str,r))+' |' for r in rows])
def pc(n,d):
    if d==0:return '—'
    return f'{100*n/d:.1f}%'
def fmt(x):return format(x,'.4g')
def median(runs,key):
    return stats.median([float(r[key]) for r in runs]) if runs else None
def get_rows():
    data=read(ROOT/'runs.csv')
    assert len(set((r['id'],r['goal_yr']) for r in data))==len(data)
    for r in data:
        assert r['integrator']=='ias15'
        assert math.isfinite(float(r['energy_rel_peak_sampled']))
        assert r['outcome'] in ('',)+OUT
        if r['outcome'] in ('intact','strained'):
            assert float(r['t_yr'])==float(r['goal_yr'])
            assert (r['outcome']=='strained')==bool(r['first_q_yr'] or r['first_rms_yr'])
        if r['outcome']=='':
            assert float(r['t_yr'])<float(r['goal_yr'])
        assert bool(int(r['loss_i']) or int(r['disruption_ii']))==(r['outcome']=='broken')
        if r['group']!='A':assert 0<=float(r['share_e_le_02'])<=1
    return data

def summarize(data,sample_pass=None):
    # Key on the original CSV data row and node. Carry only earlier terminal events.
    if sample_pass is None:
        sample_pass={1:True,10:False}
        if (ROOT/'sample_C_high.csv').exists():
            selected={r['row'] for r in read(ROOT/'sample_C_high.csv')}
            complete=[r for r in data if r['group']=='C' and r['row'] in selected and r['outcome']
                      and (int(r['goal_yr'])==10**7 or int(r['goal_yr'])==10**6 and r['outcome']=='broken')]
            sample_pass[10]=(len(complete)==len(selected)>=60 and
                             sum(r['outcome']!='broken' for r in complete)*10>=9*len(selected))
    lookup={(int(r['row']),node(r),int(r['goal_yr'])//10**6):r for r in data if r['group'] in ('C','T')}
    by_dist=[]; summary=[]; pairs=[]; status=[]; matched=[]
    for h in (1,10):
        known={}
        for j,m,a in GRID:
            if m<8:continue
            for n in LABELS:
                row=lookup.get((j,n,h))
                earlier=lookup.get((j,n,1))
                if h==10 and earlier and earlier['outcome']=='broken':
                    assert not row
                    row=earlier
                if row and row['outcome']:known[j,n]=row
        def counts(ids,n):
            runs=[known[j,n] for j in ids if (j,n) in known]
            count=Counter(r['outcome'] for r in runs)
            tot=len(ids)
            d=dict(N=tot,known=len(runs),unknown=tot-len(runs))
            for key in OUT:
                d[key]=count[key]
                d[key+'_pct_grid']=round(count[key]*100/tot,5) if tot else ''
            d['loss_i']=sum(int(r['loss_i']) for r in runs)
            d['disruption_ii']=sum(int(r['disruption_ii']) for r in runs)
            d['reached']=len([r for r in runs if float(r['t_yr'])==h*1e6])
            d['survived']=count['intact']+count['strained']
            d['median_share_e_le_02']=median(runs,'share_e_le_02')
            return d
        for mass in MASSES:
            ids=[j for j,m,a in GRID if m==mass]
            all_three=[j for j in ids if all((j,n) in known for n in LABELS)]
            verified=set()
            for a in sorted({a for j,m,a in GRID if m==mass}):
                sub=[j for j,m,aa in GRID if m==mass and aa==a]
                c=counts(sub,'C')
                gate='yes' if 10*c['survived']>=9*c['N'] else ('no' if 10*c['broken']>c['N'] else 'pending')
                if gate=='yes' and sample_pass[h]:verified.update(sub)
                for n in LABELS:
                    d=counts(sub,n)
                    by_dist.append(dict(Myr=h,mass_mjup=mass,a_au=a,node=n,**d,
                                        C_survived=c['survived'],C_gate_90=gate,
                                        C_sample_pass=int(sample_pass[h])))
            for n in LABELS:
                d=counts(ids,n)
                d['loss_i_C_verified']=sum(int(known[j,n]['loss_i']) for j in verified if (j,n) in known) if n!='C' else ''
                summary.append(dict(Myr=h,mass_mjup=mass,node=n,**d))
                matched.append(dict(Myr=h,mass_mjup=mass,node=n,**counts(all_three,n)))
            pair=Counter()
            for j in ids:
                def state(n):
                    return known.get((j,n),{}).get('outcome','unknown')
                def loss(n):
                    return int(known.get((j,n),{}).get('loss_i',0))
                both_broken=all(state(n)=='broken' for n in LABELS[1:])
                both_loss=all(loss(n) for n in LABELS[1:])
                survivor=any(state(n) in ('strained','intact') for n in LABELS[1:])
                pair['both_broken']+=both_broken
                pair['both_i']+=both_loss
                pair['both_i_C_verified']+=both_loss and j in verified
                pair['one_or_more_survive']+=survivor
                status.append(dict(Myr=h,row=j,mass_mjup=mass,a_au=GRID[j-1][2],**{n:state(n) for n in LABELS},
                                 both_broken=int(both_broken),both_i=int(both_loss),C_verified=int(j in verified)))
            pairs.append(dict(Myr=h,mass_mjup=mass,N=len(ids),**pair,
                              max_possible_both_broken=len(ids)-pair['one_or_more_survive'],
                              required_95=math.ceil(.95*len(ids))))
    for name,rows in [('summary',summary),('by_distance',by_dist),('pairs',pairs),('row_status',status),('matched',matched)]:
        emit(name,rows)
    return summary,by_dist,pairs,matched

def outcome_table(summary,h,labels=LABELS,unknown=True):
    def show(r):
        return [f"{r['mass_mjup']:g}",r['node'],r['N']]+[
            f"{r[k]} ({pc(r[k],r['N'])})" if r['N'] else '—' for k in OUT]+[r['loss_i'],r['disruption_ii']]+(
            [r['unknown']] if unknown else [])
    return table(['Mⱼ','Case','N','Broken','Strained','Intact','(i)','(ii)']+(['Unknown'] if unknown else []),
                 [show(r) for r in summary if r['Myr']==h and r['node'] in labels])
if __name__=='__main__':
    data=get_rows()
    s,d,p,m=summarize(data)
    for h in (1,10):print(outcome_table(s,h))
    print(outcome_table(m,10,unknown=False))
