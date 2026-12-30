"""Independent control measurements at the exact exposures entering the two-band test."""
from field_check import extract_all,positions
from phot import rows,write,U,DATA,ROOT,RES
import raw_ztf
import numpy as np
import hashlib,zipfile,argparse
from pathlib import Path
def sample():return [v for v in rows('color_pairs.csv',RES) if v['dataset']=='base']
def run():
    raw_ztf.replay(paired=True)
    ref=sample()
    stars=positions()
    w={r['g_id']:float(r['weight']) for r in ref}
    extract_all(stars,w,band='g')
    lookup={q['id']:q for q in rows('reduction_forced.csv') if q['use']=='1'}
    d=rows('paired.csv',RES)[0]
    assert d['dataset']=='base' and float(d['hours'])==1.
    eta=float(d['eta'])
    bands={}
    summary=[]
    for b in ('g','r'):
        allrows=rows('field_frames_g.csv' if b=='g' else 'field_frames.csv',RES)
        rec={(r['id'],r['star']):r for r in allrows}
        key=[r[b+'_id'] for r in ref]
        a=np.array([float(r['weight']) for r in ref])
        assert abs(a.sum())<1.e-8
        out=[]
        for star in stars:
            tag=star['star']
            data=[rec[i,tag] for i in key if (i,tag) in rec]
            if len(data)!=len(a):continue
            get=lambda k:np.array([float(v[k]) for v in data])
            expected=get('expected')
            change=get('residual')@a
            se=np.linalg.norm(get('se')*a)
            model=expected@np.maximum(a,0.)
            out.append(dict(band=b,star=tag,kind=star['kind'],n=len(a),change=change,formal_se=se,
                       expected_peak=model,frac=change/model,z=change/se))
        bands[b]=out
        use=[r for r in out if r['kind']!='calibrator']
        y,e,model=np.array([[r[k] for r in use] for k in ('change','formal_se','expected_peak')])
        assert len(use)>=4
        target=np.array([float(lookup[i]['target_flux'])*U for i in key])
        ap=np.array([float(lookup[i]['target_ap'])*U for i in key])
        baseline=-np.minimum(a,0.)@target
        peak=np.maximum(a,0.)@target
        assert abs((peak-baseline)-float(d[b]))<1.e-6
        for mode in ('additive','fractional'):
            x=np.ones_like(y) if mode=='additive' else model
            f=(x/e**2)@y/np.sum((x/e)**2)
            chi=np.sum(((y-f*x)/e)**2)/(len(y)-1)
            def adjust(m):
                return peak-baseline-m if mode=='additive' else peak/(1.+m)-baseline
            summary.append(dict(band=b,mode=mode,n=len(y),offset=f,formal_se=1/np.linalg.norm(x/e),
                  chi=chi,original=peak-baseline,corrected=adjust(f),median=adjust(np.median(y/x)),
                  aperture=a@ap))
    write('pair_controls.csv',bands['r']+bands['g'])
    for ans in summary:
        if ans['band']=='g':continue
        other=next(r for r in summary if r['band']=='g' and r['mode']==ans['mode'])
        for k in ['original','corrected','median','aperture']:
            ans[k+'_residual']=ans[k]-eta*other[k]
        print(ans,flush=True)
    write('pair_systematics.csv',summary)
if __name__=='__main__':
    run()
