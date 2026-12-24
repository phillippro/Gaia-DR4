"""Bounds on the role of the distant star, conditioned on example bound orbits.

The projected geometry comes from Gaia DR4 B and the fitted inner barycenter.
Depth and relative radial speed are specified scenarios, not inferred elements.
"""
import argparse,csv,json
import numpy as np
from predictions import read, OUTPUT, q, take
from epoch import CCD
from secular import subset
from wide import initial, evolve

SCENARIOS={
 'isolated':(0.,0.),'zero':(0.,0.),'approach':(0.,-.6),'recede':(0.,.6),
 'front':(-1000.,-.6),'behind':(1000.,-.6),'moderate':(0.,-.25)
}


def run(n=1200,workers=2,preview=False):
    b,=list(csv.DictReader((OUTPUT/'companion_b_dr4.csv').open()))
    assert b['source_id']=='5000774909728716544' and float(b['ref_epoch'])==2017.5
    c=CCD()
    kw=dict(b_position=[float(b[k]) for k in ['ra','dec']],b_motion=[float(b[k]) for k in ['pmra','pmdec']],
            b_epoch=2017.5,origin=[c.ra0,c.dec0],mass=.556)
    d=read('extended')
    out=OUTPUT/'evolution'
    with np.load(out/'extended_past.npz') as a:
        ix=subset(take(d,a['indices']),n,seed=429411)
        use=a['indices'][ix]
        part=take(d,use)
        compare=a['emin'][ix]<.10
        assert np.array_equal(part['chain'],a['chain'][ix])
    info=dict(source_id=b['source_id'],n=n,max_years=1.e7,parameters=kw,reference_low=int(compare.sum()),scenarios={})
    for name,(depth,speed) in SCENARIOS.items():
        p,elements=initial(part,depth,speed,**kw)
        hierarchy=elements['q_B']/part['a_C']
        print(name,'q_B/a_C',round(min(hierarchy),2),round(np.median(hierarchy),2),
              'timescale Myr',round(np.median(elements['time_C_B'])/1.e6,2),flush=True)
        if preview:continue
        if name=='isolated':p[:,21]=0.
        result=evolve(p,years=1.e7,workers=workers,tol=2.e-11)
        assert max(result['max_dH'])<1.e-5 and max(result['max_dL'])<1.e-8 and max(result['max_constraint'])<1.e-6
        assert (result['duration']>0.).all()
        low=result['emin']<.1
        stop=result['stop']
        assert set(np.unique(stop))<={0,1,2}
        if name=='isolated': assert np.mean(low!=compare)<.01
        info['scenarios'][name]=dict(depth_au=depth,speed_kms=speed,orbit={k:q(x) for k,x in elements.items()},
            qB_over_aC=q(hierarchy),min_qB_over_aC=min(hierarchy),n_low=int(low.sum()),fraction_low=low.mean(),
            n_low_complete=int((low&(stop==0)).sum()),n_close=int((stop==1).sum()),n_hierarchy=int((stop==2).sum()),
            n_changed=int((low!=compare).sum()),max_dH=max(result['max_dH']),max_dL=max(result['max_dL']),
            max_constraint=max(result['max_constraint']))
        np.savez_compressed(out/f'extended_B_{name}.npz',indices=use,**elements,**result)
        (out/'extended_B.json').write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')
        print(name,int(low.sum()),(low!=compare).sum(),flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--n',type=int,default=1200)
    cli.add_argument('--workers',type=int,default=2)
    cli.add_argument('--preview',action='store_true')
    run(**vars(cli.parse_args()))
