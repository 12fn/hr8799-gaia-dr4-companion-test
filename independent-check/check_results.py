"""Verify the CSV by direct least squares and independently scan mass profiles."""
import csv
import numpy as np
from limits import config
from search import solve
from model import Model, MS, MJ, PLX, YEAR, G
from known import eccentric

def vec(r, pre=''):
    return np.array([float(r[pre+k]) for k in ['a','e','M','w','cos_i','node','Pdays','ein','Min']])
def check(rows):
    worst=0.
    for r in rows:
        tag=r['model']
        mod=config(tag)
        p0=np.r_[np.array([2.,0.,0.,0.,0.,0.]),[float(r['null_'+k]) for k in ['Pdays','ein','Min']]]
        q0=mod.details(0,p0)['q']
        assert abs(q0-float(r['null']))<1.e-6
        for mass,pre,key in [(10.,'','delta10'),(float(r['mass25']),'lim_','delta_at_limit')]:
            if np.isnan(mass):continue
            p=vec(r,pre)
            assert 2-1.e-9<=p[0]<=3+1.e-9 and 0<=p[1]<=.2+1.e-9 and abs(p[4])<=1+1.e-9
            assert 435-1.e-8<=p[6]<=507+1.e-8 and 0<=p[7]<=float(r['ein_max'])+1.e-9
            if r['i_fixed_deg']:assert abs(np.cos(np.deg2rad(float(r['i_fixed_deg'])))-p[4])<1.e-8
            if r['node_fixed_deg']:assert abs(np.deg2rad(float(r['node_fixed_deg']))-p[5])<1.e-8
            q=mod.details(mass,p)['q']
            worst=max(worst,abs(q-q0-float(r[key])))
            if pre:assert abs(q-q0-25.)<.03
    print('rows',len(rows),'worst discrepancy in chi^2 vs direct LS',worst,flush=True)
    assert worst<1.e-5

def scan(rows):
    with open('profiles.csv','w') as f:
        w=csv.writer(f)
        w.writerow(['model','e_inner_max','plane','mass','delta','a','e','M','w','cos_i','node','Pdays','ein','Min'])
        for r in rows:
            if r['model'] not in ['DR4','free'] or (r['i_fixed_deg'] and not r['node_fixed_deg']):continue
            tag=r['model']
            ein=float(r['ein_max'])
            if ein!=0. and (tag!='DR4' or ein!=.999 or r['i_fixed_deg']):continue
            inc,node=(25,60) if r['i_fixed_deg'] else (None,None)
            mod=config(tag)
            q0=float(r['null'])
            # Challenge the chosen branch at every mass, including the crossing.
            last=vec(r)
            crosses=[]
            path=np.unique(np.r_[np.arange(.5,17.1,.5),float(r['mass25']),float(r['mass25'])+np.array([-.02,.02])])
            for j,m in enumerate(path):
                best=solve(mod,m,80 if not ein else 144,ein,inc,node,seed=17185+j,extras=[vec(r),vec(r,'lim_'),last])[0]
                val=best[0]-q0
                last=best[1:]
                w.writerow([tag,ein,'coplane' if inc else 'all',m,val,*last])
                if abs(m-float(r['mass25']))<1.e-6:assert abs(val-25)<.01
                elif (val-25)*(m-float(r['mass25']))<0:crosses.append((m,val))
                if m==10:assert abs(float(r['delta10'])-val)<1.e-4
            print('mass scan',tag,ein,inc,'additional threshold reversals',crosses,flush=True)
            assert not crosses
if __name__=='__main__':
    rows=list(csv.DictReader(open('limits.csv')))
    check(rows)
    scan(rows)
