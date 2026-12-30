"""Optional scratch-space management for the local GRAVITY archive replay.
Only compressed copies with the expected hashes and a second verified expanded
copy or a verified product may be removed. Never touch observation logs or inputs.
"""
from verify_raw import *
def retire(suf,ids,retain=True):
    root=BASE.resolve();assert root.name=='eso_work' and (root/'run').is_dir()
    inv=inventory(suf)
    rows0=rows(D/('verified'+suf+'.csv'))
    audit={r['id']:r for r in rows0}
    out=D/('products'+suf+'.csv')
    prod={r['raw']:r for r in rows(out)} if out.exists() else {}
    for k in ids:
        if k.isdigit():k=next(r['raw'] for r in rows(recipe(suf,'associations')) if r['hd']==suf and int(r['ix'])==int(k))
        r=audit[k];p=path_for(k);u=p.with_suffix('.fits')
        assert k.startswith('GRAVI.') and p.parent.resolve()==root/'raw'
        assert not p.is_symlink() and not u.is_symlink()
        if k in prod:
            q=prod[k];d=root/'run'/('obs'+suf+'_'+q['ix'])
            for field in ('vis','astro'):
                assert fingerprint(d/q[field])==q[field+'_sha']
        else:
            if not u.exists():raise ValueError(k+' not expanded')
            assert retain or inv[k]['role']=='sky'
            if not retain:
                uses=[a for a in rows(recipe(suf,'associations')) if a['sky']==k]
                for use in uses:assert use['raw'] in prod
        if u.exists():assert fingerprint(u)==r['fits_sha256']
        if p.exists():
            assert complete(p) and fingerprint(p)==r['source_sha256']
            p.unlink()
        if not retain and u.exists():u.unlink()
        print(k,int(shutil.disk_usage(root).free/1.e6),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('target',choices=['206','4747','cd','206c','gl','72946','984','13724','190406','gqlup','b206','c206'])
    a.add_argument('ids',nargs='+')
    a.add_argument('--finished',action='store_true')
    cmd=a.parse_args();retire(cmd.target,cmd.ids,not cmd.finished)

