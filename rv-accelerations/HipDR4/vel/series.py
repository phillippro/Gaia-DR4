from aip import *
import sys
def series(ids,fname):
 ids=sorted(set(map(int,ids)))
 assert 0<len(ids)<=1000
 q="SELECT TOP 400001 source_id,transit_id,rv_validity_flag,rv_invalid_reason,rv_assumed_sb2,emission_lines,radial_velocity,radial_velocity_error,obs_time_rv,outlier_status FROM gaiadr4.rvs_epoch_parameters_single WHERE source_id IN ("+','.join(map(str,ids))+")"
 if not run(q,fname):return False
 d=pd.read_parquet(fname)
 assert d.source_id.isin(ids).all() and not d.duplicated(['source_id','transit_id']).any()
 print('n requested',len(ids),'n seen',d.source_id.nunique(),'non-null',d.dropna(subset=['radial_velocity']).source_id.nunique(),'valid',d[d.rv_validity_flag==True].source_id.nunique(),'valid epochs',(d.rv_validity_flag==True).sum(),flush=True)
 return True
if __name__=='__main__':
 series(pd.read_csv(sys.argv[1]).source_id,sys.argv[2])
