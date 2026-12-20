"""Independent optimizer/linear algebra check, signed examples, variants and segmented runs."""
from limits import config,work,zero
from model import Model, G,MS,MJ,PLX,DEFAULT, YEAR, de
from search import validate,solve
from known import project,eccentric
from baseline import reconstruct
from measurements import fit
import numpy as np
import csv

def independently_project(mod,x):
    # Explicit 3-D rotations from a vector on the companion orbit, then
    # node (north through east) and the star's barycentric mass fraction.
    a,e,M,w,h,node=x[:6]
    mass=10*MJ
    E=eccentric(M+np.sqrt(G*(MS+mass)/a**3)*mod.t,e)
    xyz=np.stack([np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E),np.zeros_like(E)])
    def rot(t):
        c,s=np.cos(t),np.sin(t)
        return np.array([[c,-s,0],[s,c,0],[0,0,1.]])
    j=np.sqrt(1-h*h)
    tilt=np.array([[1.,0,0],[0,h,-j],[0,j,h]])
    rel=a*rot(node)@tilt@rot(w)@xyz
    star=-mass/(MS+mass)*rel
    planet=rel+star
    assert np.max(np.abs(star*MS+mass*planet))<1.e-14
    sky=star[[1,0]].T*PLX
    return np.r_[np.sum(mod.X[:-2,:2]*sky[:-2],axis=1),(sky[-1]-sky[-2])/mod.B]
def example(r):
    tag=r['model']
    mod=config(tag)
    p=np.array([float(r[k]) for k in ['a','e','M','w','cos_i','node','Pdays','ein','Min']])
    s=mod.details(10,p)
    obs=mod.orbit(10,p)
    print(tag,r['ein_max'],r['i_fixed_deg'],r['node_fixed_deg'],'a,e',p[:2],'i,node,w,M (deg)',np.degrees([np.arccos(p[4]),p[5],p[3],p[2]]),'P days',YEAR*2*np.pi*np.sqrt(p[0]**3/(G*(MS+10*MJ))))
    print('inner P,e,M rad',p[6:],'linear solution',s['par'],'inner a* mas',np.linalg.svd(s['par'][7:].reshape(2,2),compute_uv=False)[0])
    print('q',s['q'],'q HG',sum(s['res'][-2:]**2),'row pulls',s['res'][-2:],'secants outer,inner',s['sec'],s['inner'])
    assert abs(s['q']-float(r['chi10']))<1.e-6
    flipped=p.copy()
    flipped[3]+=np.pi
    np.testing.assert_allclose(mod.orbit(10,flipped),-obs,atol=2.e-13)
    if tag!='free':
        np.testing.assert_allclose(independently_project(mod,p),obs,atol=2.e-13)
        print('row: data, v, -L*a, v-L*a+secants',mod.datum,s['par'][2:4],-mod.L*s['par'][5:7],s['par'][2:4]-mod.L*s['par'][5:7]+s['sec']+s['inner'])
def extras():
    for tag in ['DR4','free','hip']:
        mod=config(tag)
        print('derivative validation',tag)
        validate(mod)
        d=mod.X/mod.sigma[:,None]
        print('linear acc only w/o inner',fit(mod.X,mod.y,mod.sigma))
        if tag=='hip':
            for i,n in [(None,None),(25,60)]:
                print('hip row',work((tag,0.,i,n,320,413))[:11])
    print('DR3-anchored alternative plane')
    kw=reconstruct()
    mod=Model(known=kw,weights='agis')
    q=solve(mod,0,12)[0,0]
    for i,n in [(None,None),(kw['inc'],kw['node'])]:
        print('i,node',i,n,'delta',solve(mod,10,256,0.,i,n)[0,0]-q)
    mod=config('DR4')
    for e in [.5,.8,.99,.9999]:
        null=solve(mod,0,512,e)[0]
        best=solve(mod,10,512,e)[0]
        print('inner e bound',e,'null q',null[0],'delta',best[0]-null[0],best)
    for tag in ('DR4','free'):
        mod=config(tag)
        q=zero(tag,0.)[0]
        print(tag,'a strip lower edge, delta, best a')
        for j in range(10):
            box=(2+j/10,2+(j+1)/10)
            best=solve(mod,10,144,seed=10543+j,abox=box)[0]
            print(box[0],best[0]-q,best[1])
    for tag in ['DR4','free','quoted']:
        for ein in [0.,.95] if tag=='DR4' else [0.]:
            q=zero(tag,ein)[0]
            for i,o in [(None,None),(25,60)]:
                vals=[de(config(tag),10,ein,i,o,seed=seed,nit=250,pop=16) for seed in (301,445)]
                print('DE',tag,ein,i,[(z-q,np.round(p,5)) for z,p in vals])
if __name__=='__main__':
    with open('limits.csv') as f:
        for r in csv.DictReader(f):
            if r['model'] in ['DR4','free','quoted'] and (r['i_fixed_deg']=='' or r['node_fixed_deg']!=''):
                example(r)
    extras()
