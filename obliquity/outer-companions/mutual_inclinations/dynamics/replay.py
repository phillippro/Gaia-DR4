"""Recreate individual paired search trials from the earlier 262-host study.
Run locally from this directory. Compares every used cell with archived totals.
"""
import csv, os, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
EPOCH=HERE.parent.parent/'epoch_study'
sys.path.insert(0,str(EPOCH))
import census as c

def main():
    small='--subjovian' in sys.argv
    if small:
        c.MASS=np.array([.1,.3,.55,1.,3.,5.])
        original=np.load(HERE/'paired.npz')
        with open(HERE/'host_limits.csv') as f:
            use_hosts={r['host'] for r in csv.DictReader(f) if r['direct_mass_and_vsini']=='1' and r['high_angle']=='1'}
    os.chdir(EPOCH)
    st=c.csvread(c.R/'gaia_hosts.csv')
    sel=c.csvread(c.R/'selection.csv')
    ref={(r['host'],float(r['mass_mj']),float(r['period_center_yr'])):
         [int(r[k]) for k in ['n','flagged','period_recovered']]
         for r in c.csvread(c.R/'nonannual_injections.csv')}
    data=c.epochs()
    names=[]; out=[];check=0;total=0
    for j,(r,s) in enumerate(zip(st,sel)):
        h=r['host']
        assert h==s['host'] and r['source_id']==s['source_id']
        if not int(s['use']): continue
        if small and h not in use_hosts:continue
        star={k:float(r[k]) for k in ['period_d','star_msun','dist_pc']}
        o=c.system(star,data[r['source_id']]); ids=o['ids']; z=o['z']
        rng=np.random.default_rng(c.SEED+14000+j)
        for n in [2999,512,512,512]:
            rng.normal(size=(len(z),n));rng.normal(size=(ids[-1]+1,n))
        v,k,_=c.power(o,z)
        res=c.project(o['Q'][k[0]],z) if int(r['flag']) else z
        # Recreate P,e before calling the identical injection routine. Capture
        # trial flags and recovery by recording its frequency-search results.
        shadow=np.random.default_rng(0)
        shadow.bit_generator.state=rng.bit_generator.state
        N=len(c.PER)*c.NREP
        P=np.repeat(c.PER,c.NREP)*2**shadow.uniform(-.5,.5,N)
        e=shadow.uniform(0,.7,N)
        cosi=shadow.uniform(-1,1,N)
        valid=P*365.25>=5*star['period_d']
        critical=float(r['critical_score'])
        records=[]
        orig=c.power
        def record(obj,y,*args,**kwargs):
            score,idx,a=orig(obj,y,*args,**kwargs)
            p=obj['per'][idx]
            hit=(score>critical)&((p<.85)|(p>1.15))
            rec=hit&(np.abs(np.log(p/P))<=np.log(1.25))
            records.append((hit,rec))
            return score,idx,a
        c.power=record
        try:
            rows,eff=c.injections(o,dict(star,host=h),rng,critical,res,exclude_annual=True)
        finally:
            c.power=orig
        assert len(records)==len(c.MASS)+1
        hit,rec=np.asarray(records[:-1]).transpose(1,0,2)
        for m,mass in enumerate(c.MASS):
            for k,p in enumerate(c.PER):
                section=valid&(np.repeat(c.PER,c.NREP)==p)
                v=[section.sum(),(section&hit[m]).sum(),(section&rec[m]).sum()]
                if not small or mass>=1.:
                    assert v==ref[h,mass,p], (h,mass,p,v,ref[h,mass,p])
                check+=1
                total+=v[0]
        names.append(h);out.append((P,e,cosi,hit,rec,valid))
        if len(out)%60==0: print(len(out),check,total,flush=True)
    if small:
        assert len(out)==67 and check==67*24
        for h,(p,e,ci,hit,rec,valid) in zip(names,out):
            i=list(original['host']).index(h)
            assert np.array_equal(p,original['period'][i]) and np.array_equal(e,original['ecc'][i])
            assert np.array_equal(ci,original['cosi'][i]) and np.array_equal(valid,original['valid'][i])
            assert np.array_equal(hit[3:],original['hit'][i,:3]) and np.array_equal(rec[3:],original['recovery'][i,:3])
        print('Verified pairing including all recovery bits at the three overlapping masses.')
    else:
        assert len(out)==262 and total==799398 and check==6288
    np.savez_compressed(HERE/('small.npz' if small else 'paired.npz'),host=names,mass=c.MASS,
         **{k:np.array(v)for k,v in zip(['period','ecc','cosi','hit','recovery','valid'],zip(*out))})
    if small:print('New lower-mass trials',total//2)
    else:print('Matched',check,'archived cells and',total,'eligible trials.')
if __name__=='__main__': main()
