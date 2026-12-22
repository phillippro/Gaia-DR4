"""Convert ESA DR4 DataLink CSV arrays to per-transit along-scan series."""
import argparse,hashlib
from pathlib import Path
import pandas as pd, numpy as np
from gaiamock.dr4 import reduce_epoch_astrometry
from gaiamock.dr4.uncertainties import k_for_fit
from gaiamock.dr4.template import field_template,template_score
def entry(x):
    if pd.isna(x):return None
    parts=str(x).strip('()[] ').lower().split(',')
    return [None if t.strip() in ('','null','nan','none','--') else t.strip()=='true' if t.strip() in ('true','false') else float(t.strip()) for t in parts]
def run(root,src,out):
    out.mkdir(exist_ok=True,parents=True)
    s=pd.read_csv(src)
    items=[];stats=[]
    for r in s.itertuples():
        path=root/'epoch'/f'{r.source_id}.csv'
        if not path.exists():continue
        v=pd.read_csv(path,dtype={'source_id':'int64','transit_id':'int64'})
        assert v.source_id.eq(r.source_id).all() and v.transit_id.is_unique
        for k in 'obs_time_tcb scan_pos_angle centroid_pos_al centroid_pos_error_al used_by_agis_al ccd_proc_flags'.split(): v[k]=v[k].map(entry)
        x=reduce_epoch_astrometry(v.to_dict('records'))
        q=pd.DataFrame({k:x[k] for k in ('transit_id','t_ast_yr','psi','plx_factor','ast_obs','ast_err')})
        q['source_id']=r.source_id
        k,_=k_for_fit(r.phot_g_mean_mag,r.bp_rp)
        q['sigma']=q.ast_err*k
        q['template']=field_template(q.t_ast_yr,q.transit_id,r.bp_rp)
        z=template_score(q.t_ast_yr,q.psi,q.plx_factor,q.ast_obs,q.sigma,q.template)
        stats.append(dict(source_id=r.source_id,raw=len(v),accepted=len(q),oo_n=r.n_epochs,k=k,z=z,clipped_ccds=x['n_clipped_ccds'],sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        print(r.source_id,len(v),len(q),r.n_epochs,round(z,2))
        items.append(q)
    if not items: raise ValueError('No epoch files')
    pd.DataFrame(stats).to_csv(out/'epochs_log.csv',index=False)
    pd.concat(items).to_csv(out/'epochs.csv.gz',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path('observ'))
    p.add_argument('--src',type=Path,default=Path('data/screen.csv'))
    p.add_argument('--out',type=Path,default=Path('data'))
    run(**vars(p.parse_args()))
