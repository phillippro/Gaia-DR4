"""Portable per-exposure GRAVITY replay.

Use --fetch with an explicit target and one or more 0-based observation ids.
Only public files identified in the checked CalSelector tables are requested.
Memory and disk can be limited by doing one exposure at a time. Integrity logs
and the compressed science channels are permanent. Optional --reclaim operates
only on expendable files in the dedicated ESO_RUN scratch area.
"""
from process import *
import re,time
def get(k,tag,dry=False):
    record=inventory(tag)[k];url=record['access']
    assert url=='https://dataportal.eso.org/dataPortal/file/'+k
    p=path_for(k);p.parent.mkdir(exist_ok=True,parents=True)
    if complete(p):return
    if dry:
        print(record['bytes'],url)
        return
    if p.with_suffix('.fits').exists():
        old=D/('verified'+tag+'.csv')
        if old.is_file():
            known={r['id']:r for r in rows(old)}
            if k in known and fingerprint(p.with_suffix('.fits'))==known[k]['fits_sha256']:return
    assert shutil.disk_usage(p.parent).free>=int(record['bytes'])+1.6e9
    for j in range(6):
        skip=p.exists() and p.stat().st_size>0
        header=p.with_suffix('.range%d'%j if skip else '.hdr')
        cmd=['curl','-fL','--max-time','3200','--connect-timeout','25','-sS']
        if skip:cmd+=['--continue-at','-']
        cmd+=['-D',str(header),'-o',str(p),url]
        code=subprocess.run(cmd).returncode
        if code==0 and complete(p):return
        time.sleep(min(60,2**(j+2)))
    raise IOError('Unfinished ESO transfer '+url)
def inputs(tag,i):
    a=next(r for r in rows(recipe(tag,'associations')) if r['hd']==tag and int(r['ix'])==i)
    cal=[r['selected'] for r in rows(recipe(tag,'masters')) if r['raw']==a['raw'] and r['category']!='DIAMETER_CAT']
    return cal+([a['sky']] if a['sky'] else [])+[a['raw']]
def verified(tag,ix):
    f=D/('products'+tag+'.csv');g=D/'integration_checks.csv'
    if not f.exists() or not g.exists():return None
    q=next((v for v in rows(f) if int(v['ix'])==ix),None)
    t=next((r for r in rows(g) if r['hd']==tag and int(r['ix'])==ix),None)
    if not q or not t:return None
    path=D/'integrations'/(t['label']+'.npz')
    if not path.exists():return None
    assert q['astro_sha']==t['products_sha'] and q['raw']==t['raw']
    assert path.stat().st_size==int(t['size']) and fingerprint(path)==t['integrations_sha']
    with np.load(path,allow_pickle=False) as z:
        assert z['VISDATA'].shape==(6*int(q['ndit']),int(q['nchan']))
        assert np.isfinite(z['MJD']).all()
    if tag=='gl':
        assert fingerprint(D.parent/'gl229'/'oifits'/(q['raw']+'_dualscivis.fits'))==q['vis_sha']
    return q,t
def release_products(tag,i):
    assert BASE.name=='eso_work'
    q,t=verified(tag,i);p=BASE/'run'/t['label']
    assert p.parent.resolve()==BASE.resolve()/'run'
    assert t['label']=='obs%s_%s'%(tag,i) and p.is_dir() and not p.is_symlink()
    # The two reproducible, uncompressed pipeline files are fully covered
    # by the checks above. Do not remove unrelated files in this directory.
    for key in ['astro','vis']:
        path=p/q[key]
        if not path.is_file():continue
        assert path.parent==p and path.suffix=='.fits' and not path.is_symlink()
        assert fingerprint(path)==q[key+'_sha']
        path.unlink()
    print('verified compressed integration',t['label'],'free MB',shutil.disk_usage(p).free//10**6,flush=True)
def process(tag,ids,fetch=False,reclaim=False,products=False,force=False,plan=False):
    for i in ids:
        if products:
            release_products(tag,i)
            continue
        if plan or fetch:
            for key in inputs(tag,i):get(key,tag,plan)
        if plan:continue
        if force or verified(tag,i) is None:
            one(tag,i,reclaim)
        else:print('reused',tag,i,flush=True)
        assert verified(tag,i)
        if reclaim:
            q,t=verified(tag,i)
            if q['sky']:
                uses=[a for a in rows(recipe(tag,'associations')) if a['hd']==tag and a['sky']==q['sky']]
                p=path_for(q['sky']).with_suffix('.fits')
                if p.exists() and all(verified(tag,int(r['ix'])) for r in uses):
                    retire(tag,[q['sky']],False)
            release_products(tag,i)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['206','4747','cd','206c','gl','72946','984','13724','190406','gqlup','b206','c206'])
    p.add_argument('indices',type=int,nargs='+')
    p.add_argument('--fetch',action='store_true')
    p.add_argument('--plan',action='store_true')
    p.add_argument('--reclaim',action='store_true')
    p.add_argument('--products-only',action='store_true')
    p.add_argument('--recompute',action='store_true')
    a=p.parse_args()
    process(a.tag,a.indices,a.fetch,a.reclaim,a.products_only,a.recompute,a.plan)
