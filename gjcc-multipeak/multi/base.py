"""Exactly replay the OLD v0.4 preprocessing on new inputs. Cache only local observables.
The official diagnostic columns are added only when the original solution exists."""
from peaks import M,V,E,R,checklock,np,pd,joblib,mp,argparse,KEYS,read,obs,filehash,NATIVE,add_native,json,plan,time
import features as old
import orbits
def primary(jobs):
    checklock()
    old.model=joblib.load(R/'mixed/mixed.joblib')
    old.DATA=obs(E/'field')
    old.ROWS={r['source_id']:r for r in read(E/'layout.csv')}
    assert set(r['region'] for r in old.ROWS.values())==set(plan['external_regions'])
    order=sorted(old.ROWS,key=lambda s:-int(old.ROWS[s]['n_geom'])*len(old.DATA[s]['epochs']['t_ast_yr']))
    orbits.build()
    output=[]
    start=time.monotonic()
    with mp.get_context('fork').Pool(jobs) as pool:
        for i,chunk in enumerate(pool.imap_unordered(old.work,order,chunksize=2),1):
            output.append(chunk)
            if i%400==0 or i==len(order):print('v4 periodograms and two orbits',i,len(order),time.monotonic()-start,flush=True)
    z=pd.DataFrame({k:np.concatenate([a[k] for a in output]) for k in output[0]}).sort_values(KEYS,ignore_index=True)
    assert len(z)==200000 and not z.duplicated(KEYS).any()
    z.to_parquet(M/'_base.parquet',index=False,compression='zstd')
def combine(z,exp):
    assert (z[KEYS]==exp[KEYS]).all().all()
    assert (z['check'].str.decode('ascii')==exp['hash']).all()
    assert np.allclose(z.f_ml4,exp.ml,rtol=0,atol=1e-12)
    assert np.array_equal(z.f_mp,exp.ml_period)
    z=add_native(z.drop(columns='check'),exp)
    for c in z:
        if c not in KEYS+['f_mp','f_ml4','o_oo_period','f_a_period','f_b_period']:z[c]=z[c].astype('float32')
    assert set(z)==set(KEYS+checklock()['features'])
    return z
def join():
    z=pd.read_parquet(M/'_base.parquet')
    native=E/'native.parquet'
    assert filehash(native)==json.loads((E/'native_check.json').read_text())['sha']
    exp=pd.read_parquet(native,columns=KEYS+['hash','ml','ml_period']+NATIVE).sort_values(KEYS,ignore_index=True)
    z=combine(z,exp)
    assert len(z)==200000 and exp['hash'].nunique()==len(z)
    dst=M/'fresh_features.parquet'
    z.to_parquet(dst,index=False,compression='zstd')
    (M/'base.json').write_text(json.dumps(dict(verified_al_vectors=len(z),v4_lock=filehash(V/'lock.json'),
         native=filehash(native),features=filehash(dst)),indent=2))
    print('Verified V4 proposals + native vectors',len(z))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=['primary','join','both'],nargs='?',default='both')
    ap.add_argument('--jobs',type=int,default=8);a=ap.parse_args()
    if a.stage!='join':primary(a.jobs)
    if a.stage!='primary':join()
