"""Load and audit all 200,000 legacy trials. Canonical IDs are int64, never floats."""
import os
for v in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[v]='1'
import pandas as pd,numpy as np,csv,json,sys,hashlib
from pathlib import Path
D=Path(__file__).resolve().parent
R=D.parent
sys.path.insert(0,str(R/'openorbit'))
import replay
def audit(f):
    n=0
    with f.open() as h:
        for r in csv.DictReader(h):
            assert not r['error'] and r['in_catalog'] in ('1','0')
            assert replay.audit(r)==(r['in_catalog']=='1')
            n+=1
    assert n==200000
def main():
    src=R/'openorbit/full_test.csv'
    audit(src)
    df=pd.read_csv(src,dtype={'source_id':'int64','y_sha256':'str'},low_memory=False,float_precision='round_trip')
    x=pd.read_parquet(R/'benchmark/trials.parquet')
    x=x[x.split=='test']
    assert len(df)==len(x)==200000
    assert df.groupby('kind').size().tolist()==[50000]*4
    z=x[['source_id','trial','kind','ml','ml_period','period','ecc','snr','y_hash']].merge(df,how='inner',
        validate='one_to_one',on=['source_id','trial','kind'],suffixes=('_ref',''))
    assert len(z)==200000 and (z.y_hash.str.decode('ascii')==z.y_sha256).all()
    for k in ('period','ecc','snr'):
        assert np.allclose(z[k],z[k+'_ref'],rtol=1.e-12,equal_nan=True)
    assert z.y_sha256.nunique()==200000
    stable=pd.read_csv(R/'openorbit/fits.csv',dtype={'source_id':'int64'},float_precision='round_trip')
    joined=z.merge(stable,on=['source_id','trial','kind','y_sha256','in_catalog'],how='inner',suffixes=('','_old'),validate='one_to_one')
    assert len(joined)==2048 and np.allclose(joined.period_days,joined.period_days_old,equal_nan=True)
    assert z.loc[z.slot>=8].shape[0]==197952
    details=dict(n_test=len(z),n_negative=int(sum(z.kind<2)),n_old=len(joined),n_new=len(z)-len(joined),
       sha256_checked=len(z),status_counts=z.status.value_counts().to_dict(),in_catalog=int(z.in_catalog.sum()),
       new_cpu_s=float(z.loc[z.slot>=8,'cpu_s'].sum()),errors=int(z.error.notna().sum()))
    print(details)
    (D/'legacy_check.json').write_text(json.dumps(details,indent=2))
    # Save lossless double-precision results of the public pipeline, not the temporary CSV shards.
    df.sort_values(['source_id','trial']).to_parquet(R/'openorbit/full_test.parquet',index=False,compression='zstd')
    z=z.rename(columns={'period':'P','period_days':'oo_period','in_catalog':'oo','y_sha256':'hash'})
    z['positive']=z.kind>=2
    z['noise']=np.where(z.kind%2,'scan','synthetic')
    z['G']=z.source_id.map({int(k):v['summary']['G'] for k,v in json.loads((R/'newtest/SB.json').read_text()).items()})
    z['region']=(z.source_id//(1<<49)).astype('str')
    cols=['source_id','trial','kind','hash','positive','noise','P','G','region','ecc','snr','ml','ml_period','oo','oo_period','first_pass','triage_pass','reason','status']
    z[cols].sort_values(['source_id','trial']).to_parquet(D/'legacy_pairs.parquet',index=False,compression='zstd')
if __name__=='__main__':main()
