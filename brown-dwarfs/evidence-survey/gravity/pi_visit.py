"""Reproduce public ESO exposures on the cluster in an isolated visit directory.

Input files come directly from the ESO archive. Never overwrite another
reduction. Sharing between visits is limited to hard-linked verified masters.
"""
from pathlib import Path
import sys,os,csv,shutil,hashlib,subprocess,fcntl
import numpy as np
R=Path(__file__).resolve().parent
S=R.parent/'outputs'/'eso_public'
def read(p):return list(csv.DictReader(open(p)))
def sha(path):
    m=hashlib.sha256()
    with path.open('rb') as f:
        for s in iter(lambda:f.read(2**20),b''):m.update(s)
    return m.hexdigest()
def save(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for x in rows for k in x)))
        w.writeheader();w.writerows(rows)
def link(src,dest):
    if dest.exists():
        assert sha(dest)==sha(src),('Different data already present at',dest)
    else:os.link(src,dest)
def compare(left,right,p):
    report=[]
    with np.load(left,allow_pickle=False) as l,np.load(right,allow_pickle=False) as r:
        assert set(l.files)==set(r.files)
        for key in l.files:
            x,y=l[key],r[key]
            assert x.shape==y.shape
            group=dict(key=key,n=x.size,kind=x.dtype.kind)
            if x.dtype.kind in 'SU':
                group['same']=int(np.array_equal(x,y))
                if key!='datamd5':assert group['same']
            elif x.dtype.kind in 'biu':
                group['different']=np.count_nonzero(x!=y)
            else:
                x=x.ravel();y=y.ravel()
                j=np.isfinite(x)&np.isfinite(y)
                delta=np.abs(x[j]-y[j]);ref=np.abs(x[j])
                group.update(finite=int(j.sum()),mismatch=np.count_nonzero(np.isfinite(x)!=np.isfinite(y)),
                    max=np.max(delta,initial=0.),norm=np.linalg.norm(delta)/max(np.linalg.norm(ref),1.e-18))
            report.append(group)
            if key in ['VISDATA','FLAG','REJECTION_FLAG','MJD','lambda','PHASE_MET_TELFC','VISDATA_FT']:print(group)
    save(p,report)
    return report
def process(mode,tag,night,only):
    assert tag in ['b206','c206','13724','190406','72946','984','h206','j206']
    assert night.isnumeric()
    test=night=='59454' and tag=='c206'
    plan=read(R/(tag+'_recipe_associations.csv'))
    sel=[int(r['ix']) for r in plan if r['hd']==tag and r['night']==night]
    assert sel and len(set(sel))==len(sel)
    if test:sel=[1]
    if only:
        assert set(only)<=set(sel)
        sel=only
    if tag in ('h206','j206'):
        # Check the actual calibration list before any raw download. Some
        # earlier observations are served as incomplete Raw2Raw associations.
        sci={r['raw']:r for r in read(R/('science'+tag+'.csv'))}
        assoc=read(R/(tag+'_recipe_masters.csv'))
        want={'P2VM','WAVE','EOP_PARAM','FLAT','BAD','DARK','DISP_MODEL','DIODE_POSITION','STATIC_PARAM','DIAMETER_CAT'}
        for q in plan:
            if int(q['ix']) not in sel:continue
            raw=q['raw']
            assert 'complete="true" mode="Raw2Master"' in sci[raw]['details'],raw
            matches=[r for r in assoc if r['raw']==raw]
            assert {r['category'] for r in matches}==want and len(matches)==10
            assert all(r['selected'].startswith('M.GRAVITY.') for r in matches)
    root=S/'sets'/(tag+'_'+night)
    out=root/'gravity';work=root/'eso_work'
    for f in [out,out/'integrations',work/'run',work/'raw',work/'cal',work/'home',work/'tmp',S/'cal']:
        f.mkdir(exist_ok=True,parents=True)
    os.environ.update(ESO_RUN=str(work),ESO_PREFIX=str(S/'toolchain'/'local'))
    names=['verify_raw.py','run_recipe.py','replay.py','process.py','cache.py','compact.py',
          'science'+tag+'.csv','calibrations'+tag+'.csv']+[tag+'_recipe_'+suffix+'.csv' for suffix in ('masters','associations','parameters')]
    for k in names:
        p=out/k
        if p.exists():assert sha(p)==sha(R/k),(k,'source modified')
        else:shutil.copy2(R/k,p)
    sys.path.insert(0,str(out))
    import replay as b
    assert b.D==out and b.BASE==work
    if mode=='fetch':
        ids=list(dict.fromkeys(k for i in sel for k in b.inputs(tag,i)))
        print(tag,night,len(ids),sel,flush=True)
        for k in ids:
            target=b.path_for(k)
            if target.with_suffix('.fits').is_file():continue
            if k.startswith('M.'):
                master=S/'cal'/target.name
                with (S/'cal'/('lock_'+k)).open('a') as f:
                    fcntl.flock(f,fcntl.LOCK_EX)
                    if b.complete(master):
                        link(master,target)
                        link(master.with_suffix('.hdr'),target.with_suffix('.hdr'))
                    else:
                        b.get(k,tag)
                        assert b.complete(target)
                        b.check_one(k,target)
                        link(target,master)
                        link(target.with_suffix('.hdr'),master.with_suffix('.hdr'))
            else:
                b.get(k,tag)
            assert b.complete(target)
            print('available',k,target.stat().st_size,flush=True)
        b.scan(tag,ids,False)
        journal={r['id']:r for r in read(out/('verified'+tag+'.csv'))}
        assert all(k in journal for k in ids)
        save(out/'archive_checks.csv',[journal[k] for k in ids])
        print('complete',len(ids),sum(int(journal[k]['bytes']) for k in ids),flush=True)
    elif mode=='reduce':
        if (tag,night)==('984','60991'):
            # Use an isolated reader for this split visit only.
            import compact
            from polar_pack import load_pair
            assert b.compact is compact.compact
            compact.load_file=load_pair
        # Run serially within a visit, so reused sky frames and the journal
        # have a unique owner. The original verified archives remain on ESO.
        assert (S/'toolchain'/'local'/'bin'/'esorex').exists()
        archive={r['id']:r for r in read(out/'archive_checks.csv')}
        for i in sel:
            assert all(k in archive for k in b.inputs(tag,i))
            b.process(tag,[i],reclaim=True)
            _,v=b.verified(tag,i)
            fn=v['label']+'.npz'
            prod=out/'integrations'/fn
            if test or (R/'integrations'/fn).is_file():
                table=compare(R/'integrations'/fn,prod,out/('compare_'+str(i)+'.csv'))
                q={r['key']:r for r in table}
                assert q['VISDATA']['norm']<2.e-4 and q['MJD']['max']<1.e-7
                assert q['FLAG']['different']==0
            else:link(prod,R/'integrations'/fn)
    else:raise ValueError(mode)
    print('completed',mode,tag,night,sel,flush=True)
if __name__=='__main__':process(*sys.argv[1:4],list(map(int,sys.argv[4:])))
