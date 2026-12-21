"""Make the amended tables from a single atomic runs.csv snapshot, without integrating."""
from summarize import (Counter, Path, ROOT, read, emit, OUT, table, pc, get_rows, summarize,
                       outcome_table, MASSES, median)
import math, random, datetime, sys, re

groups = ('39–141°','<39°','>141°')
def group(tilt):
    return groups[1] if tilt < 39 else groups[2] if tilt > 141 else groups[0]

def fmt(x):
    return '—' if x is None else f'{x:.4g}'

def measure(cases):
    results=[r for r in cases if r]
    n=len(cases)
    c=Counter(r['outcome'] for r in results)
    d=dict(N=n,known=len(results),unknown=n-len(results))
    for k in OUT:
        d[k]=c[k]
        d[k+'_pct_grid']=round(c[k]*100/n,5) if n else ''
        d[k+'_pct_known']=round(c[k]*100/len(results),5) if results else ''
    for k in ('loss_i','disruption_ii'):
        d[k]=sum(int(r[k]) for r in results)
    d['both_events']=sum(int(r['loss_i']) and int(r['disruption_ii']) for r in results)
    assert d['loss_i']+d['disruption_ii']-d['both_events']==d['broken']
    d['i_without_ii_outer_10k_at_stop']=sum(
        int(r['loss_i']) and not int(r['disruption_ii']) and bool(outside(r)) for r in results)
    for k in ('q','rms','q+rms'):
        d['strained_'+k]=sum(r['outcome']=='strained' and r['reason']==k for r in results)
    d['survived']=c['strained']+c['intact']
    surv=[r for r in results if r['outcome']!='broken']
    d['median_share_e_le_02']=median(results,'share_e_le_02')
    d['survivor_median_share_e_le_02']=median(surv,'share_e_le_02')
    d['survivor_median_f_emax']=median(surv,'f_emax')
    return d

def outside(r):
    return ','.join(p for p in 'edcb' if float(r[p+'_outside_end_yr'])>=10000)

def row(d):
    return [d['N']]+[f"{d[k]} ({pc(d[k],d['N'])})" if d['N'] else '—' for k in OUT]+[
        d['loss_i'], d['disruption_ii'],d['unknown']]

columns=['N','Broken','Strained','Intact','(i)','(ii)','Unknown']
data=get_rows()
before=read(ROOT/'pre_resume.csv')
assert len(before)==434 and before==data[:434]
grid={j:r for j,r in enumerate(read('tilted_orbits.csv'),1) if float(r['mass_mjup'])>=8}
assert len(grid)==484
sample=read(ROOT/'sample_C_high.csv')
draw=[int(r['row']) for r in sample]
assert draw==random.Random(87992036).sample(sorted(grid),60)
assert [int(r['row']) for r in sample if int(r['to40'])]==draw[:20]
lookup={}
for r in data:
    if r['group'] not in ('T','C') or float(r['mass_mjup'])<8:continue
    j=int(r['row'])
    src=grid[j]
    k=int(r['node'] or 0)
    for key in ('mass_mjup','a_au','e'):
        assert float(r[key])==float(src[key])
    assert math.isclose(float(r['star_msun'])+float(src['mass_mjup'])*.00095458,1.47,abs_tol=1e-9)
    assert r['model']==('L10' if float(src['mass_mjup'])<=10 else 'L115')
    assert float(r['epsilon'])==1.e-8 and r['id']==('T' if k else 'C')+f'{j:04d}_{k}'
    assert math.isclose(float(r['M']),float(src['M0_deg_2017.5']))
    assert abs(math.remainder(float(r['omega'])+float(r['Omega'])-float(src['w_star_deg'])-
                              float(src['Omega_deg'])-180,360))<1.e-6
    if k:
        assert float(r['inc'])==float(src['inc_deg'])
        assert float(r['Omega'])==float(src['Omega_deg'])+180*(k==2)
        I=float(src[f'I{k}_deg'])
        assert float(r['tilt_min'])-.006<=I<=float(r['tilt_max'])+.006
    else:
        assert float(r['inc'])==26.873 and float(r['Omega'])==62.185
    h=int(r['goal_yr'])//1000000
    assert h in (1,10,40)
    if h>1:assert lookup[j,k,1 if h==10 else 10]['outcome'] in ('intact','strained')
    if r['outcome']:lookup[j,k,h]=r

def result(j,k,h):
    for t in (1,10,40):
        if t>h:break
        r=lookup.get((j,k,t))
        if r and (r['outcome']=='broken' or t==h):return r
    return None

cstats=[]
passed={}
for h,ids in ((1,list(grid)),(10,draw),(40,draw[:20])):
    d=measure([result(j,0,h) for j in ids])
    gate=('pending' if d['unknown'] else 'pass' if d['survived']*10>=9*len(ids) else 'fail')
    passed[h]=gate=='pass'
    cstats.append(dict(Myr=h,gate=gate,**d))
emit('C_samples',cstats)
summary,distance,pairs,matched=summarize(data,passed)
tilts=[]
details=[]
long=[]
for h in (1,10):
    eligible={(d['mass_mjup'],d['a_au']) for d in distance if d['Myr']==h and d['node']=='C'
              and d['C_gate_90']=='yes' and passed[h]}
    for m in [None]+MASSES:
        for node in [0,1,2,None]:
            which=(1,2) if node is None else [node]
            target=[(j,k) for j,r in grid.items() if m is None or float(r['mass_mjup'])==m for k in which]
            for g in ('All',*groups):
                ids=[(j,k) for j,k in target if g=='All' or
                     group(float(grid[j][f'I{k}_deg']) if k else 0)==g]
                d=measure([result(j,k,h) for j,k in ids])
                d['loss_i_C_verified']=sum(int(r['loss_i']) for j,k in ids if k and (r:=result(j,k,h))
                                    and (float(r['mass_mjup']),float(r['a_au'])) in eligible)
                label={None:'I1+I2',0:'C',1:'I1',2:'I2'}[node]
                tilts.append(dict(Myr=h,mass_mjup=m or 'All',node=label,tilt=g,**d))
                if g=='All' and m and node is not None:
                    ref=next(x for x in summary if (x['Myr'],x['mass_mjup'],x['node'])==(h,m,label))
                    assert all(ref[k]==d[k] for k in ['N','unknown',*OUT,'loss_i','disruption_ii'])
    for j,src in grid.items():
        for k in (1,2):
            i=src[f'I{k}_deg']
            r=result(j,k,h)
            c=result(j,0,h)
            details.append(dict(Myr=h,row=j,mass_mjup=src['mass_mjup'],a_au=src['a_au'],node=f'I{k}',
                            tilt_initial_deg=i,tilt=group(float(i)),
                            outcome=r['outcome'] if r else 'unknown',reason=r['reason'] if r else '',
                            loss_i=r['loss_i'] if r else '',disruption_ii=r['disruption_ii'] if r else '',
                            outer_10k_at_stop=outside(r) if r else '',
                            C_same_row=c['outcome'] if c else 'unknown',
                            C_verified=int((float(src['mass_mjup']),float(src['a_au'])) in eligible)))
emit('by_tilt',tilts)
emit('node_status',details)
for h,ids in ((10,draw),(40,draw[:20])):
    for m,a in sorted({(float(grid[j]['mass_mjup']),float(grid[j]['a_au'])) for j in ids}):
        sub=[j for j in ids if float(grid[j]['mass_mjup'])==m and float(grid[j]['a_au'])==a]
        long.append(dict(Myr=h,mass_mjup=m,a_au=a,**measure([result(j,0,h) for j in sub])))
emit('C_samples_by_distance',long)
def totals(h,g='All',node='I1+I2'):
    return next(d for d in tilts if d['node']==node and d['mass_mjup']=='All'
                and d['Myr']==h and d['tilt']==g)
def events(h):
    return Counter(r['reason'] for j in grid for k in (1,2) if (r:=result(j,k,h)) and r['outcome']=='broken')
def survivors(h):
    return [r for j in grid for k in (1,2) if (r:=result(j,k,h)) and r['outcome'] in ('intact','strained')]

# Published-mass and fixed-total controls, compared at the same 10 Myr endpoint.
b={r['model']:r for r in data if r['group']=='B' and r['goal_yr']=='10000000'}
bt={r['model']:r for r in data if r['group']=='Btotal' and r['goal_yr']=='10000000'}
assert b.keys()==bt.keys() and len(b)==5
def biggest_change(field):
    return max(abs(float(b[m][p+field])-float(bt[m][p+field])) for m in b for p in 'edcb')
for g,n in (('A',1),('B',5),('Btotal',5)):
    for h in (1,10):
        assert len([r for r in data if r['group']==g and r['outcome']=='intact' and
                    int(r['goal_yr'])==h*10**6])==n
echeck=[read(ROOT/f'ias15_{name}.csv') for name in ('reference','native')]
assert len(echeck[0])==len(echeck[1])==20 and all(
    (r['id'],r['outcome'])==(s['id'],s['outcome']) for r,s in zip(*echeck))
def err(k):
    return max(abs(float(r[k])-float(s[k])) for r,s in zip(*echeck))
def worst(key):
    return max(data,key=lambda r:float(r[key]))
def peak(key):
    r=worst(key)
    return f"{r[key]} ({r['id']}, {float(r['t_yr'])/1.e6:.4g} Myr)"
def survivors_text(h):
    subset=survivors(h)
    if not subset:return ''
    v=totals(h)
    return (f"At {h} Myr, {v['strained_q']} survivors crossed only the periastron threshold, "
            f"{v['strained_rms']} only the RMS threshold and {v['strained_q+rms']} both. "
            f"Among {len(subset)} confirmed survivors the median fraction of time at e ≤ 0.2 was "
            f"{pc(median(subset,'share_e_le_02'),1)}, and the median maximum eccentricity was "
            f"{fmt(median(subset,'f_emax'))}.")
def event_table():
    def explain(code):
        if code.startswith('distance_'):
            bodies=', '.join(x.split('_')[1] for x in code.split('+'))
            return 'Sustained distance departure of '+bodies
        if code.startswith('escape_'):return 'Ejection of '+code[-1]
        if code.startswith('impact_S'):return 'Stellar impact of '+code[-1]
        if code.startswith('impact_'):return 'Collision of '+code[-2]+' and '+code[-1]
        raise ValueError(code)
    a,b=events(1),events(10)
    return table(['Terminal event','By 1 Myr','Additional in extensions','By 10 Myr, known'],
                 [[explain(k),a[k],b[k]-a[k],b[k]] for k,n in b.most_common()])
def overlap_table():
    return table(['Myr','(i) alone','(ii) alone','Both','Total broken',
                  'Of (i) alone, ≥10 kyr outside for b–e at stop'],
                 [[h,d['loss_i']-d['both_events'],d['disruption_ii']-d['both_events'],
                   d['both_events'],d['broken'],d['i_without_ii_outer_10k_at_stop']]
                  for h in (1,10) for d in [totals(h)]])
def pct(x):
    return pc(x,1) if x is not None else '—'
def tilt_table():
    return table(['Myr','Initial tilt']+columns+['Median time at e ≤ 0.2¹','Median peak e¹'],
                 [[h,g]+row(d)+[pct(d['survivor_median_share_e_le_02']),fmt(d['survivor_median_f_emax'])]
                  for h in (1,10) for g in (*groups,'All') for d in [totals(h,g)]])
def verified(h):
    return len([r for r in distance if r['node']=='C' and r['Myr']==h and
                r['C_gate_90']=='yes' and passed[h]])
def ntotal(h):
    return len([r for r in distance if r['node']=='C' and r['Myr']==h])
def cumulative_table(h):
    return outcome_table(summary,h)
def paired():
    return table(['Mⱼ','Rows','95% needed','Both broken','Both (i)','Both (i), C verified',
                  '≥1 survives','Most possible both broken'],
                 [[f"{d['mass_mjup']:g}"]+[d[k] for k in
                   ('N','required_95','both_broken','both_i','both_i_C_verified','one_or_more_survive',
                    'max_possible_both_broken')] for d in pairs if d['Myr']==10])
def comparisons():
    return table(['Control C','Myr']+columns+['Surviving / N','90% test'],
                 [[label,d['Myr']]+row(d)+[pc(d['survived'],d['N']),d['gate']]
                  for label,d in zip(['Full grid','Random','Nested random'],cstats)])
def group_table():
    return table(['Myr','Node','Tilt']+columns,[[h,n,g]+row(totals(h,g,n))
                 for h in (1,10) for n in ('I1','I2') for g in groups])
def log_end():
    value=(ROOT/'resume.log').read_text()
    peaks=re.findall(r'peakMB ([0-9.]+)',value)
    return max(map(float,peaks)) if peaks else 0

v1,v10=totals(1),totals(10)
known1=v1['known']
known10=v10['known']
tilted_tail=[r for r in data if r['group']=='T' and r['goal_yr']=='10000000']
touched=sum(bool(r['outcome']) for r in tilted_tail)
partial=[r for r in data if not r['outcome']]
def qualifying_cutoffs():
    return [m for m in MASSES if passed[10] and all(
        p['both_i_C_verified']>=p['required_95'] for p in pairs if p['Myr']==10 and p['mass_mjup']>=m)]
cutoffs=qualifying_cutoffs()  # controls A, B and Btotal independently checked above
decision=(f'Stability closes the tilt escape above mass {min(cutoffs):g} Mⱼ' if cutoffs
          else 'the escape stays open')
assert all(result(j,1,1)['disruption_ii']=='1' and result(j,1,1)['loss_i']=='0' and
           result(j,2,1)['outcome']=='strained' for j in (1278,1279))
top=next(r for r in pairs if r['Myr']==10 and r['mass_mjup']==12.5)
second=next(r for r in pairs if r['Myr']==10 and r['mass_mjup']==11.5)
assert second['both_broken']==13 and second['both_i_C_verified']==1
both1=sum(r['both_broken'] for r in pairs if r['Myr']==1)
bothloss1=sum(r['both_i'] for r in pairs if r['Myr']==1)
assert known1==968 and v1['broken']==totals(1,groups[0])['broken']
assert all(result(j,2,10)['reason']=='impact_Sf' and result(j,0,10)['outcome']=='intact'
           for j in (1278,1279))
times=' and '.join(f"{float(result(j,2,10)['t_yr'])/1e6:.2f}" for j in (1278,1279))
ceiling=(f"At **12.5 Mⱼ**, {top['both_broken']}/2 rows broke on both nodes by 10 Myr, "
         f"but **{top['both_i']}/2 lost f on both nodes**. Both corresponding C controls were intact. "
         'On I1, row 1278 broke through sustained distance departures of e and d, and row 1279 through c. '
         f'On I2, both were strained at 1 Myr and f hit the star at {times} Myr respectively.')
stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC')
final='--final' in sys.argv
title='Time-limited result' if final else 'Interim snapshot'
selection='Its planned random sample is 300 rows with both nodes and coplanar controls after the main campaign.'
if (ROOT/'sample_e02_06.csv').exists():
    sample_next=read(ROOT/'sample_e02_06.csv')
    assert len({r['row'] for r in sample_next})==len(sample_next)==300
    assert all(float(r['mass_mjup'])>=8 and float(r['e'])==.6 for r in sample_next)
    selection=('The [random 300-row draw](results/sample_e02_06.csv) is saved for that later stage. '
               'It contains input rows only. No outcome is inferred from it.')
control10=totals(10,node='C')
partial_count=Counter(r['group'] for r in partial)
out=f"""# HR 8799 | Stability of tilted inner companions

**{title} · {stamp}**

**{decision}**. The note keeps its present conditions.

{ceiling}

At **11.5 Mⱼ**, all 13 rows broke on both nodes by 10 Myr. Only **1/13 lost f on both nodes**. All 13 matched C controls remained intact.

At 10 Myr the test requires both nodes to be broken for at least 95% of all rows at **every** mass at or above the proposed cutoff, at least 90% survival in B, and adequate same-duration C survival. Disruption of b–e alone cannot establish closure. Every candidate cutoff includes 12.5 Mⱼ.

The main grid contains 484 rows at 8–12.5 Mⱼ, all at e = 0.2. At 1 Myr, {known1}/968 tilted cases have known outcomes, with **{v1['broken']} broken, {v1['strained']} strained and {v1['intact']} intact**. Only the 39–141° group broke. Across the 484 rows, {both1} broke on both nodes and {bothloss1} lost f on both nodes.

At 10 Myr, {known10}/968 are determined, including {v1['broken']} earlier breaks and {touched} newly classified extensions. **{v10['unknown']} are unknown**. Among the {v1['survived']} survivors at 1 Myr, another {v10['broken']-v1['broken']} broke, {v10['strained']} reached 10 Myr strained and {v10['intact']} reached it intact. The longer integrations follow a mass-interleaved queue. Early failures and faster finishes are overrepresented in the determinate set.

## Initial tilt to b–e

{tilt_table()}

¹ Medians across trajectories that actually survived to that horizon. The low-e share measures time spent in the selected range, a likelihood consideration only. Each tilt is assigned once using the original I1 or I2, including the boundaries in 39–141°. All 46 cases above 141° are I2, as close as 17.54° to the retrograde plane. There are no tilted cases below 39° in this mass range. The coplanar B and C controls are all below 39°. A has no f.

(i) is loss of f, including stellar collision. (ii) is disruption of b–e. A collision involving both counts in both columns and once in the broken total. Only (i) with the required C comparison is eligible as a tilt effect. With (ii) alone retuning the outer resonance might restore stability.

{overlap_table()}

The last column flags possible concurrent outer disruption. At an early loss of f the run stops, so a b–e planet already outside its band for ≥10 kyr could still have returned before the target. The inherited monitor assigns distance failures only at the target. These flags preserve that convention and caution against inferring the sequence of causes from the terminal event alone.

{event_table()}

{survivors_text(1)}

{survivors_text(10)}

## Controls and comparison at equal duration

- **A** used b–e alone from [Zurlo et al. 2022, Table 7, Model 1](https://arxiv.org/pdf/2207.10684#page=21). It was intact at 1 and 10 Myr. No earlier random-phase Zurlo B run was present. Amendment 1 replaced that design.
- **B** used the coplanar [Lagrange et al. 2026, Extended Data Table 4](https://arxiv.org/pdf/2609.20996#page=33) configurations 10, 11, 115, 14 and 18 at their arbitrary epoch. All 5/5 were intact at 1 and 10 Myr, so the stop condition did not apply. The star in that table is 1.47 M☉. The separate fixed-total Btotal comparison also gave 5/5 intact at both horizons. At 10 Myr changing that convention altered the largest b–e eccentricity maxima by at most {biggest_change('_emax'):.4g} in absolute eccentricity and the maximum semimajor axes by at most {biggest_change('_amax'):.4g} au.
- **C** kept the row's mass, a, e, mean anomaly and companion longitude of periastron, with f in the prograde b–e plane. The matched tilt runs used exactly the same b–e. The inherited nearest-mass choice assigns Model 10 to 8–10 Mⱼ and Model 115 to 11.5–12.5 Mⱼ. No resonance was retuned. Before production tilts, 60 controls were drawn without replacement for 10 Myr, including 20 for 40 Myr. [Draw](results/sample_C_high.csv) · [Random controls by mass and distance](results/C_samples_by_distance.csv)

{comparisons()}

Including extensions outside the random draw, {control10['known']} C cases have determined 10 Myr outcomes, with {control10['survived']} survivors. The 40 Myr controls had zero initial tilt. Neither of the other tilt groups contains a 40 Myr run.

The pre-existing cell test requires established C survivors in at least 90% of the full grid cell at the same mass and a. The random-control requirement also applies at 10 and 40 Myr. At 1 Myr {verified(1)}/{ntotal(1)} cells qualify, with {v1['loss_i_C_verified']} qualifying (i) cases. At 10 Myr {verified(10)}/{ntotal(10)} qualify, with {v10['loss_i_C_verified']} qualifying (i) cases. Unverified cells support no attribution. [Exact comparisons](results/by_distance.csv) · [Rows with C and both nodes known](results/matched.csv)

## Outcomes by mass and node

Each percentage uses **all N input rows** in the indicated bin and node. With unknown outcomes it is the established portion of the bin, a lower bound for that class. No rate is extrapolated from partially covered bins. Breaks carry forward. C here includes all available controls, including extensions outside the random sample. [Full counts and medians](results/summary.csv) · [Mass × node × tilt, with shares among both all and known cases](results/by_tilt.csv)

### 1 Myr

{cumulative_table(1)}

### 10 Myr

{cumulative_table(10)}

### 10 Myr paired decision

{paired()}

The final column allows every unresolved row to break on both nodes unless a survivor already precludes that. The threshold is on paired input rows, never on the pooled node count. [Row decisions](results/row_status.csv) · [Initial tilts and individual matches](results/node_status.csv)

### Node outcomes in each tilt group

{group_table()}

## Geometry and integration checks

- The saved preflight for data row 1229 (penalty **20.36**) gave the star's north/east reflex position at 2017.5 as −0.034057/−0.275733 mas. I1 adds 180° to the stellar argument of periastron, I2 adds 180° to Ω instead. They give 82.1394° and 132.2202° to b–e. Agreement with independent projection over 65 phases was within 2.73 × 10⁻¹⁷ au after line-of-sight reflection. This verifies the [geometry](results/geometry.csv). The underlying epoch observations, weights and nuisance fit are absent, so 20.36 itself was not independently refitted.
- C and both nodes use Jacobi elements in f, e, d, c, b order, with star plus f exactly 1.47 M☉. Relative to adding f on top of 1.47 M☉ this lengthens the two-body inner period by 0.259–0.405% across these masses. Row 1229 uses the tabulated starting phase, then a dynamical period of 2.33289 yr versus 2.32531 yr in the grid. For A, conversion from heliocentric to Jacobi changes d's starting a from 26.452 to 25.816 au and c's from 40.986 to 42.047 au. The round trip preserved the Cartesian state to 3.2 × 10⁻¹⁴ au or au/yr.
- REBOUND 5.2.5 adaptive IAS15 throughout. A and B used ε = 10⁻⁹. In the [saved 20-case check](results/verify.log) to 100 kyr or an earlier event, the native ε = 10⁻⁸ production setting agreed with reference IAS15 at 10⁻⁹ on 20/20 classes. The maximum differences in peak e of f and low-e time fraction were {err('f_emax'):.3g} and {err('share_e_le_02'):.3g}. Restart equality was checked. This is a short numerical check, with no guarantee of pointwise agreement over Myr. Three irreversible impacts from identical native first segments are reused when their jobs come up.
- Across the [per-run records](results/runs.csv), maximum terminal |ΔE/E₀| was {peak('energy_rel_end')}. The maximum sampled error was {peak('energy_rel_peak_sampled')}, measured roughly every 100 yr and at outputs. The file records ranges and terminal eccentricities for f and b–e, tilt range, time fraction e ≤ 0.2, strain crossings and both loss flags.
- Broken takes priority over strained. Stellar contact uses 1.44 R☉. Each planet was assigned 1 Rⱼ for contact. Escape requires outward unbound motion beyond 1,000 au. For b–e the existing finite-time proxy for permanent departure is at least the last 10 kyr continuously outside the published radial envelope expanded by 10%. Strain means periapse below 0.05 au or maximum pairwise RMS tilt among b–e above 10°. Tides and GR were omitted. See [method and restart details](METHOD.md).

## Scope and limits

The original 434 records, including 412 C outcomes, were preserved byte for byte. Ten interrupted C states were resumed. Workers ran from 17:35:33 UTC on 20 December to 01:33:00 UTC on 21 December 2026 on ten CPU cores in user systemd scopes capped at 16 GiB. The largest logged scope peak was {log_end():.1f} MB. Of {len(data):,} unique records, {len(partial)} deadline-limited records have blank outcomes ({partial_count['T']} tilted and {partial_count['C']} controls), all included in the unknown counts. The final check matched 1,449 latest states and three saved terminal impacts. [Run log](results/resume.log) · [Verification](results/audit.log)

The 10 Myr survivor campaign is incomplete. The random 50 tilted survivors for 40 Myr cannot yet be drawn. No tilted 40 Myr, 5–7 Mⱼ or larger-e integrations were reached in the required order. A long C control alone says nothing about a tilted survivor at 40 Myr.

The present-day e ≤ 0.2 cut was self-imposed. Larger-e orbits can also fit the epochs. The separate grid has 13,869 rows, including 2,312 at ≥8 Mⱼ, all those 2,312 at its **e = 0.6 edge**. {selection} Values above 0.6 were not mapped. A 7.5° Ω grid and 0.1 steps in cos i can miss narrow islands. These are grid counts, without prior or posterior weights.

[Lagrange et al. 2026](https://arxiv.org/pdf/2609.20996) studied coplanar five-planet resonance, including a 360 Myr integration and chaos maps for 10–18 Mⱼ near 2–3.3 au. They found 10–15 Mⱼ near 3 au compatible with stability (pp. 5, 17). The brief also credits Ormel 2026 (p. 12) for treating f as dynamically decoupled without simulating it, and [Thompson et al. 2023, §4.7](https://arxiv.org/pdf/2210.14213) for MEGNO tests at 3.75 Mⱼ and 4–5 au, including a noncoplanar orbit surviving 0.75 Myr.
"""
tmp=Path('RESULT.md.new')
tmp.write_text(out)
tmp.replace('RESULT.md')
print(title,stamp,'known 1 and 10 Myr',known1,known10,'C tests',passed,'partial',len(partial))
