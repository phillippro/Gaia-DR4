"""Prepare compact numerical inputs using a locally verified Gaia epoch cache."""
from pathlib import Path
import json,sys,argparse,hashlib
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
DST=HERE/'inputs'
TAU='2452378776434477184'
BASIS=['east','north','mu_e','mu_n','pf']
METHODS=('median','weighted')

def read(p):
    return pd.read_csv(p,sep='\t',dtype={'source_id':str,'transit_id':str},float_precision='round_trip')
def save(k,t):
    pd.DataFrame(t).to_csv(DST/(k+'.tsv'),sep='\t',float_format='%.17g',index=False)
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def prepare(val):
    assert digest(HERE/'Protocol.md')=='907af35138495169acc22ec5aba1d99bebc7f377949c7f263e668232aa0a9a2b'
    sys.path.insert(0,str(val))
    import data,fetch,bright
    ref=val/'results/bright'
    locked=json.loads((ref/'summary.json').read_text())['digests']
    for file,code in locked.items():
        assert digest(val/file)==code,file
    root=val/'work'
    manifest=json.loads((val/'bright_inputs.json').read_text())
    epoch=manifest['tables'].copy()
    for sid,sha in epoch.items():
        assert digest(root/'bright'/(sid+'.csv'))==sha
    main=json.loads((val/'inputs.json').read_text())['files']
    for file in ['bright.csv','matched.csv']:
        fetch.verify((root/file).read_bytes(),main[file])
    pilot=read(val/'results/controls.tsv').set_index('source_id')
    orig=bright.cache(offline=True)
    pool=bright.collect(orig,root/'bright')
    orig=orig[orig.status=='included'].copy()
    train_ids=set(orig.loc[orig.split=='train','source_id'])
    test_ids=set(orig.loc[orig.split=='test','source_id'])
    assert len(train_ids)==58 and len(test_ids)==25 and len(pool)==83
    pilot_data=pd.concat([pd.read_csv(root/name,dtype={'source_id':str}) for name in
                                  ['bright.csv','matched.csv']],ignore_index=True)
    assert set(pilot_data.source_id)==set(pilot.index)
    pilot_data['split']=np.where(pilot_data.source_id==TAU,'target','pilot')
    for r in pilot_data.itertuples():
        sid=r.source_id
        file='astro.csv' if sid==TAU else sid+'.csv'
        fetch.verify((root/file).read_bytes(),main[file])
        epoch[sid]=digest(root/file)
        pool[sid]=data.Epochs(root/file,sid) if sid==TAU else data.Epochs(root/file,sid,plx=r.parallax,rv=0.)
    assert len(pool)==93
    stars=pd.concat([orig,pilot_data],ignore_index=True)[['source_id','split','phot_g_mean_mag','bp_rp','parallax','ra','dec','ruwe']]
    stars['pilot_name']=stars.source_id.map(pilot.label)
    stars['G']=stars.phot_g_mean_mag
    stars['color']=stars.bp_rp
    save('stellar',stars.drop(columns=['phot_g_mean_mag','bp_rp']))
    print('Checked all raw epochs. Preparing group omissions.',flush=True)
    visits=[]
    counts=[]
    fold_all=[]
    for j,sid in enumerate(stars.source_id):
        s=pool[sid]
        y=s.reduce()[-1]
        a=pd.DataFrame(s.h,columns=BASIS)
        a['source_id']=sid
        a['transit_id']=s.ids
        a['group']=s.groups
        a['year_offset']=s.time
        a['fov']=s.fov
        a['row']=s.row
        a['ccd']=s.mask.sum(axis=1)
        for k in ['g_mag','ac_rate','zeta','multipeak','blended']:
            a[k]=s.d[k].to_numpy()
        for m in METHODS:
            a[m]=1000*y[m]
        if sid in pilot.index:
            off=np.linalg.lstsq(np.c_[s.h,np.ones(len(a))],a['median'].to_numpy(),rcond=None)[0][-1]
            np.testing.assert_allclose(off,pilot.loc[sid].offset_uas,atol=1.e-4)
        visits.append(a)
        groups=np.unique(s.groups)
        fold=np.empty((len(groups),len(s.ids),2))
        for k,g in enumerate(groups):
            red=s.reduce(s.groups!=g)[-1]
            for mi,m in enumerate(METHODS):
                fold[k,:,mi]=red[m]*1000.
        counts.append(dict(source_id=sid,n=len(a),groups=len(groups),ccd=s.mask.sum(),
                         gate4=(s.mask&(s.gate==4)).sum(),sat=(s.mask&s.sat).sum()))
        fold_all.append(fold.reshape(-1,2))
        if j%15==14:
            print('Reduced',j+1,'stars.',flush=True)
    save('visits',pd.concat(visits,ignore_index=True))
    save('counts',counts)
    np.savez_compressed(DST/'folds.npz',y=np.vstack(fold_all))
    for old,new in [('model','old_model'),('test_stars','old_test'),('target','old_target')]:
        (DST/(new+'.tsv')).write_bytes((ref/(old+'.tsv')).read_bytes())
    meta=dict(parent='https://github.com/phillippro/Gaia-DR4/tree/934f2b766416e540b7715ae40b532286d3598f0d/tau-ceti/validation',
             parent_sha256=locked,epoch_sha256=epoch,protocol=digest(HERE/'Protocol.md'),
             n_stars=len(pool),n_groups=sum(r['groups'] for r in counts),n_visits=sum(r['n'] for r in counts),
             n_ccd=int(sum(r['ccd'] for r in counts)),fold_rows=sum(len(f) for f in fold_all))
    (DST/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    print('Final',meta['n_stars'],meta['n_groups'],meta['n_visits'],meta['n_ccd'],meta['fold_rows'],flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('validation',type=Path)
    prepare(ap.parse_args().validation.resolve())
