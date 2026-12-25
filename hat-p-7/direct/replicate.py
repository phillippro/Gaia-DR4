"""Generate the independent 96-pair check described in replication.md."""
import argparse
import json
from pathlib import Path
import os
import sys
import tempfile

import numpy as np
import pandas as pd
import rebound as rb

from prepare import digest, ROOT, BATCH

ORBIT_SEED, PHASE_SEED = 2026122301, 2026122302
N = 96


def draw(path, info):
    assert digest(path.read_bytes())==info['sha256']
    df=pd.read_csv(path)
    assert len(df)==info['rows']
    rng=np.random.default_rng(ORBIT_SEED)
    indices=rng.choice(len(df),size=N,replace=True)
    d=df.iloc[indices].rename(columns={
        'mass_MJ':'mass','P_year':'period','a_au':'sma','e':'ecc',
        'omega_star_rad':'w','Mstar_solar':'star'
    })[['star','mass','period','sma','ecc','w']].reset_index(drop=True)
    d['source']=indices
    for name in ['phi','Mb','Mc','MB','nodeB','wB']:
        d[name]=rng.uniform(0,2*np.pi,N)
    d['IB']=rng.uniform(40,140,N)
    d['qc']=d.sma*(1-d.ecc)
    d['tB']=8/(15*np.pi)*(730**3/(d.period*.15))*(1-.7**2)**1.5
    d['id']=1000+np.arange(N)
    d['phase']=0
    d[['Mb','Mc','MB']]=np.random.default_rng(PHASE_SEED).uniform(0,2*np.pi,(N,3))
    return d


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('posterior',type=Path,nargs='?')
    p.add_argument('--out',type=Path,default=ROOT/'work/recreated')
    args=p.parse_args()
    if any((args.out/k).exists() for k in ('rep_states.txt','rep_ic.tsv','rep_initial.json')):
        raise FileExistsError('Use an unused destination to protect saved states.')
    info=json.loads((ROOT/'inputs'/'initial.json').read_text())
    assert digest((BATCH/'screen.py').read_bytes())==info['screen_sha256']
    assert rb.__version__==info['rebound']=='4.6.0'
    if args.posterior:
        data=draw(args.posterior,info).to_csv(index=False).encode()
    else:
        data=(ROOT/'inputs'/'rep_ic.tsv').read_bytes().replace(b'\t',b',')
        assert digest(data)==json.loads((ROOT/'inputs'/'rep_initial.json').read_text())['ic_sha256']
    sys.path.insert(0,str(BATCH))
    old=Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp)/'ic.csv').write_bytes(data)
        try:
            os.chdir(tmp)
            import screen
        finally:
            os.chdir(old)
    assert Path(screen.__file__).resolve()==BATCH/'screen.py'
    ic=screen.D
    assert len(ic)==N and np.array_equal(ic.id,1000+np.arange(N))
    assert (ic.phase==0).all() and np.isfinite(ic.to_numpy()).all()
    assert ((ic.ecc>=0)&(ic.ecc<1)&(ic.qc>0)).all()
    lines=[]
    max_delta=0.
    for i,d in ic.iterrows():
        rel=[]
        for B in [0,1]:
            s=screen.start(d,B)
            row=[2*i+B,int(d.id),int(d.phase),B,int(d.source),float(d.qc),s.G,s.particles[1].n,s.N]
            for body in s.particles:
                row.extend([body.m,body.r,*body.xyz,*body.vxyz])
            assert np.isfinite(row).all()
            lines.append(' '.join(map(str,row)))
            b,c=s.orbits()[:2]
            assert abs(b.a-3)<1.e-10 and abs(c.a*(1-c.e)-d.qc)<1.e-10
            rel.append(np.array([[*(p-s.particles[0]).xyz,*(p-s.particles[0]).vxyz] for p in s.particles[1:3]]))
        max_delta=max(max_delta,np.abs(rel[1]-rel[0]).max())
    assert max_delta<1.e-12
    states=('\n'.join(lines)+'\n').encode()
    metadata={key:info[key] for key in ['file','rows','sha256','screen_sha256','rebound','pandas','numpy']}
    metadata.update(sample='KPF sensitivity, independent Monte Carlo draws, one phase each',
                    orbit_seed=ORBIT_SEED,phase_seed=PHASE_SEED,
                    ic_sha256=digest(data),states_sha256=digest(states),
                    max_initial_relative_coordinate_difference=float(max_delta))
    args.out.mkdir(parents=True,exist_ok=True)
    (args.out/'rep_initial.json').write_text(json.dumps(metadata,indent=2)+'\n')
    (args.out/'rep_ic.tsv').write_bytes(data.replace(b',',b'\t'))
    (args.out/'rep_states.txt').write_bytes(states)
    print('Draws, unique row numbers, unique c orbits, start above 10 au, start below 3 au')
    print(len(ic),ic.source.nunique(),len(ic.iloc[:,:6].drop_duplicates()),(ic.qc>10).sum(),(ic.qc<3).sum())
    print(metadata['states_sha256'])


if __name__=='__main__':
    main()
