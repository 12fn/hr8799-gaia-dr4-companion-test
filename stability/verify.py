"""Numerical cross-checks with IAS15, including checkpoint restart and high tilts."""
from campaign import (ct, sys, mp, time, Path, initialize, config, b_configs, ROOT,
    collect, output, start_run, save, restore, rows_of, write_csv, native, controls, EPS)
ROWS=(1117,1094,1149,1229,1254,1274,1278,2216,4668,5716)
def check_restart():
    cfg=list(b_configs())[2]
    s=initialize(cfg)
    s.integrate(100)
    path=Path('tmp/test.state')
    save(s,path,12.5)
    s.integrate(200)
    ref=output(s,cfg,200,0)
    v,cpu=restore(path)
    assert cpu==12.5
    v.integrate(200)
    assert output(v,cfg,200,0)==ref
    assert [p.xyz+p.vxyz for p in s.particles]==[p.xyz+p.vxyz for p in v.particles]
    path.unlink()
    print('restart identical, native build =',native)
def check_b():
    cfg=list(b_configs())[2]
    for eps in (1e-9,EPS):
        s=initialize(cfg)
        s.integrator.epsilon=eps
        t0=time.process_time()
        s.integrate(50000)
        r=output(s,cfg,50000,time.process_time()-t0)
        print(native,eps,*[r[x] for x in ('outcome','steps','energy_rel_peak_sampled','f_emax','b_emax','cpu_s')])

def pair(cfg):
    s=start_run(cfg,EPS if native else 1.e-9)
    t0=time.process_time()
    s.integrate(100000)
    return output(s,cfg,100000,time.process_time()-t0)

def compare():
    ref=rows_of(ROOT/'ias15_reference.csv')
    test=rows_of(ROOT/'ias15_native.csv')
    print('class matches',sum(a['outcome']==b['outcome'] for a,b in zip(ref,test)),'of',len(test))
    for col in ('share_e_le_02','f_emax','q_min','tilt_min','tilt_max','e_emax','d_emax','c_emax','b_emax'):
        print(col,'maximum absolute difference',max(abs(float(a[col])-float(b[col])) for a,b in zip(ref,test)))
    for runs in (ref,test):
        print('epsilon',runs[0]['epsilon'],'cpu',sum(float(a['cpu_s']) for a in runs),'peak error',
              max(float(a['energy_rel_peak_sampled']) for a in runs))
    for a,b in zip(ref,test):
        print(a['id'],a['outcome'],b['outcome'],a['t_yr'],b['t_yr'],a['f_emax'],b['f_emax'],a['share_e_le_02'],b['share_e_le_02'])
    assert len(ref)==len(test)==20 and all(a['id']==b['id'] and a['outcome']==b['outcome'] for a,b in zip(ref,test))
    assert max(float(a['energy_rel_peak_sampled']) for a in test)<1e-7

if __name__=='__main__':
    check_restart()
    if 'bench' in sys.argv:check_b()
    else:
        controls()
        with mp.get_context('fork').Pool(10) as pool:
            rows=pool.map(pair,[config(j,k) for j in ROWS for k in (1,2)])
        write_csv(ROOT/('ias15_native.csv' if native else 'ias15_reference.csv'),rows)
        if native: compare()
