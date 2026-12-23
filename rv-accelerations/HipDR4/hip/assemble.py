from legacy import *
r=pd.read_csv('java_ref.csv').set_index('hip')
r['orig_code']='-'
r['iad_strict']=r.java_ok
r['iad_ok']=True
v=pd.read_parquet('java.parquet')
backup=r[r.method.isna()].index
many(backup)
hist=[];records=[]
for hip in backup:
 a,d,lines=merge(hip)
 for k,val in d.items():
  if k!='hip':r.loc[hip,k]=val
 records.extend([str(hip)+'|'+l for l in lines])
 hist.append(pd.DataFrame(a,columns=v.columns))
v=pd.concat([v,*hist],ignore_index=True).sort_values('hip',kind='stable')
for name in ('hip','row_geo','row_res','iorb'):v[name]=v[name].astype('int32')
v['source_id']=v.hip.map(r.source_id)
r.n_ok=r.n_ok.astype('int32')
assert np.array_equal(v.groupby('hip').size().values,r.n_ok.values)
assert len(r)==v.source_id.nunique()==10307 and np.isfinite(v.values).all() and (v.sig>0).all()
assert v.source_id.dtype==np.int64 and r.source_id.dtype==np.int64
print('total',len(v),'per source',r.n_ok.describe())
print(r.groupby('method').agg(n=('source_id','size'),nobs=('n_ok','sum'),strict=('iad_strict','sum')).to_string())
print(r.loc[backup,['orig_code','n_ok','infl','e_ra','e_dec']].to_string())
print('full',r[r.iad_strict][['offmax','errmax','errmax_all']].quantile([0,.5,.95,.99,1]))
r.reset_index().to_parquet('ref.parquet',index=False,compression='zstd')
v.to_parquet('scans.parquet',index=False,compression='zstd')
Path('hip1_obs.txt').write_text('\n'.join(records)+'\n')
Path('orig.sha256').write_text(''.join(hashlib.sha256(Path(f'orig_{i}.html').read_bytes()).hexdigest()+f'  orig_{i}.html\n' for i in backup))
