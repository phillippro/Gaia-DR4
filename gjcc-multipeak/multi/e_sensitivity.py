"""Post-reveal paired comparison of retaining or omitting the e=0.84 start.
Keep the original gate, matched selection, rank model, and astrometric inputs fixed.
Run from the project root with python -B multi/e_sensitivity.py historic --jobs 2.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse, importlib.util
from bench import Pcols,Scols
from peaks import (M,V,R,KEYS,NATIVE,read,obs,make,array,digest,filehash,partition,
                   labels,fields,seeds,version4,gate,mp,time,json,np,pd,joblib)
from learn import check,oldcols,ranking
import features
from base import combine

def read_json(path):
    return json.loads(path.read_text())

def low_engine(folder):
    """Compile a temporary copy. Only the additional high-e starting branch is disabled."""
    p=Path(folder)/'refine.py'
    p.write_bytes((M/'refine.py').read_bytes())
    src=(M/'refine.cpp').read_text()
    start='        for(int j=0;j<9;j++){\n            double m=j*pi2/9;'
    end='        if(best2<1.e99&&opt(p2)<best)p=p2;'
    assert src.count(start)==src.count(end)==1
    original=src[src.index(start):src.index(end)+len(end)]
    assert original.count('opt(p2)')==1 and original.count('opt(p)')==1
    assert original.count('.84*')==2 and src.count(original)==1
    mod=src.replace(original,'        if(best>=1.e99)throw 2;\n        best=opt(p);',1)
    assert '.84*' not in mod and 'opt(p2)' not in mod and mod.count('best=opt(p);')==1
    p.with_suffix('.cpp').write_text(mod)
    spec=importlib.util.spec_from_file_location('refine_low_start',p)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.build()
    return module.refine

def data4(path,meta,native,jobs):
    if path.exists():
        assert filehash(path)==meta['features']
        return pd.read_parquet(path)
    print('Rebuilding absent 0.4 features in memory',flush=True)
    features.DATA=DATA
    features.ROWS=ROWS
    features.model=joblib.load(R/'mixed/mixed.joblib')
    with mp.get_context('fork').Pool(jobs) as pool:
        chunks=list(pool.imap_unordered(features.work,list(ROWS),chunksize=2))
    frame=pd.DataFrame({k:np.concatenate([c[k] for c in chunks]) for k in chunks[0]})
    return combine(frame.sort_values(KEYS,ignore_index=True),native)

def rerun(sid):
    d=DATA[str(sid)]
    all_i=ROUTED[sid]
    take=SLOT[all_i]>=0
    row=all_i[take]
    Y,_=make(ROWS[str(sid)],d)
    yy=np.array(Y[TRIAL[all_i]],order='C')
    assert [digest(y) for y in yy]==HASH[all_i].tolist()
    a=array(d)
    # Recreate double-precision starting periods. Seeds cached as float32 are not fit inputs.
    seed,ch=seeds(a,yy,BASE[all_i],CHAN[all_i])
    seed=seed[take];ch=ch[take]
    np.testing.assert_array_equal(seed.astype('float32'),SEED32[row])
    np.testing.assert_array_equal(ch,CHCACHE[row])
    sol=LOWFIT(a,yy[take],seed,ch)
    sol.update(seed=seed,clean=ch)
    return SLOT[row],np.stack([sol[k] for k in fields],axis=-1)

def paired(rows,loc,flags,which,sub,group,sid,selected):
    result=dict(phase=which,subset=sub,group=group,n=int(loc.sum()),
                hosts=np.unique(sid[loc]).size,selected=int((selected&loc).sum()))
    for tag,(a,b) in flags.items():
        full=int((a&loc).sum());low=int((b&loc).sum())
        gain=int((a&~b&loc).sum());loss=int((~a&b&loc).sum())
        assert full-low==gain-loss
        for key,x in [('full',full),('low',low),('gain',gain),('lost',loss),('net',full-low)]:
            result[tag+'_'+key]=x
    rows.append(result)

def run(which,jobs):
    global LOWFIT,DATA,ROWS,ROUTED,SLOT,TRIAL,HASH,BASE,CHAN,SEED32,CHCACHE
    check()
    folder=M/'former' if which=='historic' else M
    out=folder/'results'
    receipt=read_json(folder/'predicted.json')
    cache=M/(which+'_orbit.npz')
    meta_path=M/(which+'_receipt.json')
    meta=read_json(meta_path)
    assert receipt['model']==filehash(M/'lock.json')
    assert receipt['receipt']==filehash(meta_path) and meta['phase']==which
    assert receipt['pred']==filehash(folder/'predictions.parquet')
    assert filehash(cache)==meta['orbit'] and meta['keys']==labels and meta['fields']==fields
    assert len(labels)==12
    field,layout,native,feat=partition(which)
    assert filehash(native)==meta['native']
    p=pd.read_parquet(folder/'predictions.parquet')
    d=pd.read_parquet(out/'decisions.parquet')
    cols=KEYS+['positive','hash','P','e','ml','ml_period']+NATIVE
    t=pd.read_parquet(native,columns=cols).sort_values(KEYS,ignore_index=True)
    assert len(t)==receipt['n']==meta['inputs'] and len(t)==(100000 if which=='historic' else 200000)
    assert not t.duplicated(KEYS).any() and t[KEYS].equals(p[KEYS])
    assert np.array_equal(d[KEYS].to_numpy(),t[KEYS].to_numpy()) and (d.positive==t.positive).all()
    DATA=obs(field);ROWS={r['source_id']:r for r in read(layout)}
    x=data4(feat,meta,t,jobs)
    assert x[KEYS].equals(t[KEYS])
    y=version4(x)
    assert np.array_equal(y.hy_period,p.v4_period)
    with np.load(cache,allow_pickle=False) as data:
        idx=data['idx'];z=data['z'];pp=data['period']
    assert np.array_equal(idx,np.flatnonzero(gate(x,y)))
    assert np.array_equal(idx,np.flatnonzero(p.multi))
    assert len(idx)==receipt['n_multi']==meta['routed']
    assert z.shape==(len(idx),len(labels),len(fields)) and np.isfinite(z).all()
    np.testing.assert_array_equal(z[:,:,0],pp.astype('float32'))
    old=x[oldcols].to_numpy()
    positive=t.positive.to_numpy(bool)
    lost3=positive&d.matched_v4.to_numpy(bool)&~(np.abs(old/t.P.to_numpy()[:,None]-1)<.05).any(1)
    selected=positive&d.matched_v5.to_numpy(bool)
    if which=='historic':
        cases=pd.read_csv(M/'cases4590.csv',dtype={'source_id':'int64'})
        assert len(cases)==4590 and t.loc[lost3,KEYS+['hash']].astype({'trial':'int64'}).reset_index(drop=True).equals(cases)
    # Unrouted rows, if present, retain their old three candidates and unchanged top choice.
    universe=lost3|selected
    runpos=np.flatnonzero(universe[idx])
    sub=idx[runpos]
    assert len(sub)>0
    model=joblib.load(M/'frozen.joblib')
    def score(seedfit,periods):
        votes=ranking(x,sub,seedfit,periods,model['rank'],model['columns'])
        cands=np.column_stack([old[sub],periods])
        best=votes.argmax(axis=1)
        top=cands[np.arange(len(sub)),best]
        assert np.isfinite(top).all()
        return cands,votes,best,top
    ca,va,ia,pa=score(z[runpos],pp[runpos])
    np.testing.assert_array_equal(pa,p.v5_period.to_numpy()[sub])
    np.testing.assert_array_equal(ia,p.v5_peak.to_numpy()[sub])
    np.testing.assert_allclose(va.max(1),p.v5_rel.to_numpy()[sub],rtol=0,atol=1.e-12)
    if (folder/'candidates.parquet').exists():
        assert filehash(folder/'candidates.parquet')==receipt['candidates']
        cand=pd.read_parquet(folder/'candidates.parquet')
        assert cand[KEYS].equals(t[KEYS])
        np.testing.assert_array_equal(ca,cand.iloc[sub][Pcols].to_numpy())
        np.testing.assert_allclose(va,cand.iloc[sub][Scols].to_numpy(),rtol=0,atol=1.e-12)
    assert np.array_equal(p.v4_period[~p.multi],p.v5_period[~p.multi])
    ROUTED=t.iloc[idx].groupby('source_id').indices
    SLOT=np.full(len(idx),-1,int);SLOT[runpos]=np.arange(len(sub))
    TRIAL=t.trial.to_numpy()[idx];HASH=t['hash'].to_numpy()[idx]
    BASE=y.hy_period.to_numpy()[idx]
    CHAN=(y.r_clean.to_numpy()[idx]>y.r_raw.to_numpy()[idx]).astype(int)
    SEED32=z[:,:,fields.index('seed')];CHCACHE=z[:,:,fields.index('clean')]
    work=sorted(t.iloc[sub].source_id.unique(),key=lambda sid:-len(ROUTED[sid])*len(DATA[str(sid)]['epochs']['t_ast_yr']))
    print('Cache and rank replay matched',which,len(sub),'rows',len(work),'hosts',flush=True)
    start=time.monotonic()
    used=np.zeros(len(sub),bool)
    zl=np.empty_like(z[runpos]);pl=np.empty_like(pp[runpos])
    with TemporaryDirectory(prefix='gjcc_e_') as tmp:
        LOWFIT=low_engine(tmp)
        with mp.get_context('fork').Pool(jobs) as pool:
            for j,(loc,v) in enumerate(pool.imap_unordered(rerun,work,chunksize=2),1):
                assert not used[loc].any() and np.isfinite(v).all()
                used[loc]=True;zl[loc]=v;pl[loc]=v[:,:,0]
                if j%400==0 or j==len(work):print(j,len(work),used.sum(),round(time.monotonic()-start,2),flush=True)
    assert used.all()
    # Every full result explicitly compared both optimizations and retained the lower chi-square.
    assert (z[runpos,:,fields.index('rchi')]<=zl[:,:,fields.index('rchi')]+1.e-6).all()
    cb,vb,ib,pb=score(zl,pl)
    truth=t.P.to_numpy()
    def events(cands,top):
        anyok=(np.abs(old/truth[:,None]-1)<.05).any(1)
        anyok[sub]=(np.abs(cands/truth[sub,None]-1)<.05).any(1)
        period=p.v5_period.to_numpy(copy=True)
        period[sub]=top
        correct=np.abs(period/truth-1)<.05
        assert not (universe&correct&~anyok).any()
        return anyok,correct,correct&selected
    a=events(ca,pa);b=events(cb,pb)
    np.testing.assert_array_equal(a[2],d.matched_v5_correct)
    flags=dict(zip(('any','top1','recovery'),zip(a,b)))
    eb=np.searchsorted([.30,.60,.80],t.e.to_numpy(),side='right')
    rows=[]
    reference=pd.read_csv(out/'recovery_path.csv')
    for key,u in [('lost3',lost3),('v5_selected',selected)]:
        for label,loc in [('all',u)]+[('e_bin_'+str(i),u&(eb==i)) for i in range(4)]:
            paired(rows,loc,flags,which,key,label,t.source_id.to_numpy(),selected)
            expected=reference[(reference.subset==key)&(reference.group==label)]
            if loc.any():
                r=expected.iloc[0];z0=rows[-1]
                assert (r.n,r.any_correct,r.top1,r.right_match)==(z0['n'],z0['any_full'],z0['top1_full'],z0['recovery_full'])
    report=pd.DataFrame(rows)
    report.to_csv(out/'e_sensitivity.csv',index=False)
    print(report.to_string(index=False),flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O to preserve all validation checks')
    parser=argparse.ArgumentParser()
    parser.add_argument('phase',choices=['historic','fresh'])
    parser.add_argument('--jobs',type=int,default=2)
    a=parser.parse_args()
    if a.jobs<=0:parser.error('--jobs must be positive')
    run(a.phase,a.jobs)
