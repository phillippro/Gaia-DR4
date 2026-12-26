"""Run the prospective protocol with a pinned tau-ceti/validation checkout.

Default operation uses local files. The --download option uses public DR4
TAP and DataLink endpoints. Incomplete cohorts abort before any scoring.
The --test-existing option replays the original sample on archived visits.
"""
import sys, argparse, json
from pathlib import Path
from analyze import (np,pd,D,P,TAU,OUT,TRIALS,METHODS,ROWS,load,close,describe)
from detector import robust,design
from omit import response
from select_next import check,epoch_url,catalog_url
from prepare import digest
SEED=1070048

def acquire(val,dest,download):
    sources=check()
    sys.path.insert(0,str(val))
    meta=json.loads((D/'metadata.json').read_text())
    for name in ['data.py','bright.py','bright_archive.py']:
        assert digest(val/name)==meta['parent_sha256'][name]
    import bright,bright_archive as archive
    from fetch import fingerprint
    cache=dest/'cache'
    cache.mkdir(exist_ok=True)
    url=catalog_url(sources.source_id)
    path=cache/'sources.csv'
    archive.request(path,url,not download,fingerprint)
    stamps={path.name:dict(url=url,sha256=digest(path))}
    info=pd.read_csv(path,dtype={'source_id':str})
    assert len(info)>0 and set(info.source_id)<=set(sources.source_id)
    a=sources.merge(info,on='source_id',how='left',validate='one_to_one',indicator=True)
    t=(a.ref_epoch-2016.)*.001
    dra=(a.ra-a.dr3_ra+180)%360.-180.
    d=np.hypot(3600*np.cos(np.deg2rad(a.dr3_dec))*dra-t*a.dr3_pmra,
               3600*(a.dec-a.dr3_dec)-t*a.dr3_pmdec)
    a['separation_arcsec']=d
    blue=a.bp_rp.between(.245,.545,inclusive='left')
    red=a.bp_rp.between(1.545,1.845,inclusive='right')
    same=((a.side=='blue')&blue)|((a.side=='red')&red)
    a['status']=np.select([a._merge!='both',~np.isfinite(d),d>1.,~a.phot_g_mean_mag.between(2.81,3.81),~same],
                        ['no_id','no_motion','position','G','color'],default='candidate')
    a=a.drop(columns='_merge')
    ids=a.loc[a.status=='candidate','source_id'].tolist()
    for j in range(0,len(ids),8):
        batch=ids[j:j+8]
        url=epoch_url(batch)
        path=cache/f'packet_{j:02d}.raw'
        data=archive.request(path,url,not download,lambda raw:archive.table_map(raw,batch))
        stamps[path.name]=dict(url=url,sha256=digest(path))
        for sid,buf in archive.table_map(data,batch).items():
            f=cache/(sid+'.csv')
            if not f.exists():
                f.write_bytes(buf)
            assert f.read_bytes()==buf
            stamps[f.name]=dict(sha256=digest(f))
    manifest=dest/'manifest.json'
    if manifest.exists():
        assert json.loads(manifest.read_text())==stamps
    else:
        manifest.write_text(json.dumps(stamps,indent=2)+'\n')
    pool=bright.collect(a,cache)
    a.to_csv(dest/'roster.tsv',sep='\t',index=False)
    keep=a[a.status=='included'].copy()
    print('Statuses:',a.status.value_counts().to_dict(),flush=True)
    if not len(keep):
        raise RuntimeError('No accepted sources. Inspect the roster.')
    frames=[]
    for s in keep.source_id:
        star=pool[s]
        f=pd.DataFrame(star.h,columns=ROWS)
        f['source_id']=s
        f['year_offset']=star.time
        f['transit_id']=star.ids
        for m,v in star.reduce()[-1].items():
            f[m]=1000.*v
        frames.append(f)
    visits=pd.concat(frames,ignore_index=True)
    visits.to_csv(dest/'visits.tsv',sep='\t',index=False,float_format='%.17g')
    return keep,visits

def score(stars,v,old=False):
    train=load('training')
    X=design(train)
    XX=design(stars)
    assert set(stars.source_id)==set(v.source_id)
    assert set(train.source_id).isdisjoint(stars.source_id)
    assert TAU not in set(stars.source_id)
    tid=np.random.default_rng(1070031).integers(len(train),size=(TRIALS,len(train)))
    rows=[]
    details=[]
    draws=load('bootstrap')
    hist={sid:a for sid,a in v.groupby('source_id')}
    for m in METHODS:
        z=np.array([response(hist[s],m)[:3] for s in stars.source_id])
        t=train[m+'_offset'].values
        for k,name in [(2,'G_only'),(3,'affine')]:
            b=robust(X[None,:,:k],t[None])[0]
            if k==2:
                db=np.vstack([robust(X[j][:,:,:k],t[j]) for j in np.array_split(tid,20)])
            else:
                db=draws[[m+'_intercept',m+'_G',m+'_color']].to_numpy()
            y=XX[:,:k]@b
            lo=db@XX[:,:k].T
            def effect(p):
                w=p[...,None]
                return np.sqrt(z[:,0,:])-np.sqrt(np.maximum(0.,z[:,0,:]+w*(z[:,1,:]+w*z[:,2,:])))
            def contrast(a):
                return a[...,1]-.5*(a[...,0]+a[...,2])
            change=effect(y)
            central=contrast(change)
            boot=contrast(effect(lo))
            for i,sid in enumerate(stars.source_id):
                details.append(dict(method=m,model=name,source_id=sid,side=stars.side.iloc[i],prediction=y[i],
                                    D160=change[i,0],D385=change[i,1],D642=change[i,2],contrast=central[i]))
            for subset in ['all']+([] if old else ['blue','red']):
                g=np.arange(len(stars)) if subset=='all' else np.flatnonzero(stars.side.to_numpy()==subset)
                if not len(g):
                    continue
                idx=np.random.default_rng(SEED if not old else 1070032).choice(g,(TRIALS,len(g)))
                dist=np.median(np.take_along_axis(boot,idx,axis=1),axis=1)
                d=describe(central[g],dist)
                if old and name=='affine':
                    p=load('summary',OUT)
                    r=p[(p.method==m)&(p.endpoint=='contrast')&(p.correction=='external')].iloc[0]
                    for col in ['median','lower','upper']:
                        close(r[col],d[col])
                    per=load('contrasts',OUT)
                    close(per[(per.method==m)&(per.correction=='external')].set_index('source_id').loc[stars.source_id].contrast,central)
                verdict='descriptive'
                if not old and m=='median' and name=='G_only' and subset=='all' and len(g)>=20 and min(
                    sum(stars.side==s) for s in ['blue','red'])>=5:
                    verdict='positive' if d['lower']>0 else ('negative' if d['upper']<0 else 'inconclusive')
                rows.append(dict(method=m,model=name,sample=subset,verdict=verdict,count=len(g),**d))
    return pd.DataFrame(rows),pd.DataFrame(details)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--validation',type=Path)
    parser.add_argument('--output',required=True,type=Path)
    parser.add_argument('--test-existing',action='store_true')
    parser.add_argument('--download',action='store_true')
    args=parser.parse_args()
    check()
    dest=args.output.resolve()
    if dest in (D,OUT):
        raise ValueError('Use a separate folder')
    dest.mkdir(exist_ok=True,parents=True)
    if args.test_existing:
        assert not args.download
        s=load('sample').query("split=='test'").copy()
        s['side']='original'
        v=load('visits').query('source_id!=@TAU')
        label='old_test'
    else:
        if not args.validation:
            parser.error('The prospective analysis requires --validation')
        s,v=acquire(args.validation.resolve(),dest,args.download)
        label='new_cohort'
    summary,details=score(s,v,args.test_existing)
    summary.to_csv(dest/(label+'_summary.tsv'),sep='\t',index=False)
    details.to_csv(dest/(label+'_stars.tsv'),sep='\t',index=False)
    print(label,summary.round(3).to_string(index=False))
