"""Run the frozen search on actual Gaia per-transit AL data, no injected labels needed."""
from blind import checklock,infer,H,R,E,KEYS,np,pd,joblib
from features import proposal,add_native,NATIVE,digest
import multiprocessing as mp
import json,sys,argparse,gzip,os
from pathlib import Path
from gaiamock import dr4
import gaiamock
def loadobs(path):
    f=gzip.open if path.name.endswith('.gz') else open
    with f(path,'rt') as stream:return json.load(stream)
def prepare():
    global ml4
    ml4=joblib.load(R/'mixed/mixed.joblib')
def process(d):
    e=d['epochs'];meta={k:(np.nan if v is None else v) for k,v in d['metadata'].items()}
    sid=int(d['summary']['source_id']);n=len(e['ast_obs'])
    assert int(meta['source_id'])==sid
    raw=dict(source_id=sid,G=float(meta['phot_g_mean_mag']),n=n,region=str(d['summary'].get('region','')))
    if n<30 or np.ptp(e['t_ast_yr'])<1 or not (raw['G']<16):
        return raw,None,None
    y=np.asarray(e['ast_obs'],float)
    assert np.isfinite(y).all()
    raw['input_sha256']=digest(y)
    # Perspective, if significant, is handled within the native fit only, as for release 0.3 data.
    perspective=dr4.perspective_inputs(meta) if all(f in meta for f in ('pmra','pmdec','radial_velocity','parallax','ra','dec')) else None
    f=dr4.fit_catalog_solution(e['t_ast_yr'],e['psi'],e['plx_factor'],y,e['ast_err'],
        meta['phot_g_mean_mag'],meta.get('bp_rp',np.nan),meta.get('tentative_parallax_bias',np.nan),
        source_id=sid,transit_id=e['transit_id'],ipd_frac_multi_peak=meta.get('ipd_frac_multi_peak',np.nan),
        run_jackknife=False,perspective=perspective)
    assert raw['input_sha256']==digest(y) and np.isclose(f['k'],d['summary']['k'],rtol=1e-6,atol=0)
    out={k:f.get(k) for k in NATIVE}
    out['oo_period']=f.get('period_days',np.nan)
    raw.update(oo=int(f['in_catalog']),status=f['status'],oo_error=f.get('error',''),
               perspective_corrected=f['perspective_corrected'],oo_period=out['oo_period'])
    v=proposal(d,y[None,:],ml4)
    return raw,{k:u[0] for k,u in v.items()},out
def search(path,out,jobs=1):
    assert gaiamock.__version__=='1.1.0'
    lock=checklock()
    data=loadobs(path)
    with mp.get_context('fork').Pool(jobs,initializer=prepare) as pool:
        rows=list(pool.imap(process,data.values(),chunksize=6))
    ok=[a for a in rows if a[1] is not None]
    if not ok:raise ValueError('No eligible G<16 source with 30 transits and a one-year baseline')
    meta,feat,orig=map(pd.DataFrame,zip(*ok))
    x=add_native(feat,orig)
    for c in x:
        if c not in ('f_mp','f_ml4','o_oo_period','f_a_period','f_b_period'):x[c]=x[c].astype('float32')
    v=infer(x,lock)
    inputs=['f_a_period','f_b_period','f_a_cvgain','f_b_cvgain','f_a_ecc','f_b_ecc','o_a0_over_error','o_rel_sig','o_parallax_over_error']
    table=pd.concat([meta,x[inputs],v],axis=1)
    table['review']=np.where(table.hy_deploy&table.oo.eq(1),
        np.where((table.hy_period/table.oo_period-1).abs()<.05,'both_agree','both_disagree'),
        np.where(table.hy_deploy,'hy_only',np.where(table.oo.eq(1),'oo_only','none')))
    table=table.sort_values(['hy_deploy','hy'],ascending=False)
    out.parent.mkdir(exist_ok=True,parents=True)
    table.to_csv(out,index=False)
    skipped=[a[0] for a in rows if a[1] is None]
    pd.DataFrame(skipped,columns=['source_id','G','n','region']).to_csv(out.with_name(out.stem+'_skipped.csv'),index=False)
    print('evaluated',len(table),'skipped',len(skipped),'OO numerical issues',table.oo_error.fillna('').ne('').sum())
    print(table.review.value_counts())
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--data',type=Path,default=E/'field/SB.json.gz')
    ap.add_argument('--out',type=Path,default=H/'observed.csv')
    ap.add_argument('--jobs',type=int,default=2)
    a=ap.parse_args();search(a.data,a.out,a.jobs)
