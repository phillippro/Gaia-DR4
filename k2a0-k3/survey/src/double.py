"""Separate follow-up for double-lined RVS transits, using only valid paired measurements."""
from delivery import AIP,read,job,ET
from pathlib import Path
import pandas as pd,numpy as np,os,time,io,json,sys
from multiprocessing import Pool
from follow import velocity
from driver import stringify
side=int(os.environ['SIDE'])
x=pd.read_csv('input/sample.csv')
x=x[x.side==side]
stars={r.source_id:r for r in x.itertuples()}
p=Path('raw/sb2.parquet')
cols='source_id transit_id obs_time_rv radial_velocity_primary radial_velocity_primary_error rv_validity_flag_primary radial_velocity_secondary radial_velocity_secondary_error rv_validity_flag_secondary'.split()
if not p.exists():
 q='SELECT '+','.join(cols)+' FROM gaiadr4.rvs_epoch_parameters_double WHERE source_id IN ('+','.join(map(str,x.source_id))+')'
 u=job(AIP+'tap/async',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=300000),Path('raw/sb2.tap'))
 n=int(next(t.text for t in ET.fromstring(read(u)).iter() if t.attrib.get('id')=='nrows'))
 print('RVS double expected',n)
 blob=read(u+'/results/parquet',timeout=300)
 assert len(pd.read_parquet(io.BytesIO(blob)))==n
 p.write_bytes(blob)
v=pd.read_parquet(p)
assert not v.duplicated(['source_id','transit_id']).any() and set(v.source_id)<=set(stars)
v['t']=v.obs_time_rv-2739.375
v['good']=v.rv_validity_flag_primary.eq(True)&v.rv_validity_flag_secondary.eq(True)&np.isfinite(v.t)
for line in ('primary','secondary'):
 v['good']&=v['radial_velocity_'+line].between(-1000,1000)&v['radial_velocity_'+line+'_error'].between(.0001,1000)
print('Double-lined archive',len(v),v.source_id.nunique(),int(v.good.sum()),v.loc[v.good,'source_id'].nunique())
if 'fetch' in sys.argv:sys.exit()
visits=dict(list(pd.concat([pd.read_pickle('work/'+s+'.pkl') for s in ['pilot','survey']]).groupby('source_id')))
def one(item):
 sid,rv=item
 r=stars[sid]
 a=json.loads(Path('work/al/'+str(sid)+'.json').read_text())
 rp=Path('work/retry/'+str(sid)+'.json')
 if rp.exists():a=json.loads(rp.read_text()).get('al',a)
 y=rv[rv.good]
 row=dict(source_id=str(sid),sb2_raw=len(rv),sb2_n=len(y))
 if len(y)>=14 and np.floor(y.t).nunique()>=8:
    # The two labels are tested independently. No summed evidence and no mixing of single- and double-line velocities.
    for line in ['primary','secondary']:
        d=rv.rename(columns={'radial_velocity_'+line:'radial_velocity','radial_velocity_'+line+'_error':'radial_velocity_error'})
        w=velocity(r,visits[sid],d,a)
        for key in ('rv_status','joint_bic','joint_P','joint_rv_gain','rv_K','rv_rms0','rv_rms1'):
            if key in w:row[line+'_'+key]=w[key]
 return row
with Pool(int(os.environ['SLURM_CPUS_PER_TASK'])) as pool:rows=pool.map(one,list(v.groupby('source_id')),chunksize=1)
pd.DataFrame(rows).to_csv('output/double%d.csv'%side,index=False)
print('Done',len(rows),time.ctime())
