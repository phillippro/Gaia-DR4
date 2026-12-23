import concurrent.futures as cf
from series import *
def targets():
 f=Path('../parent.csv')
 if f.is_file():
  p=pd.read_csv(f,dtype={'source_id':'int64'})
 else:
  p=pd.read_parquet('../prev/DR4_Acceleration_Xmatch.parquet',columns=['source_id','n_gaia','hip_ok','ap_n','lam_n','ap_ambiguous','retained'])
  p=p[p.hip_ok&p.retained&((p.n_gaia>0)|(p.lam_n>0)|((p.ap_n>0)&p.ap_ambiguous.eq(False)))]
 assert len(p)==p.source_id.nunique()==10307 and (p.n_gaia>0).sum()==10274
 return p.sort_values('source_id').reset_index(drop=True)
def block(j):
 x=ids[j:j+800];fname=f"gaia/rvs{j//800:02d}.parquet"
 return bool(series(x,fname))
if __name__=='__main__':
 p=targets();ids=p.source_id.tolist()
 Path('gaia').mkdir(exist_ok=True)
 with cf.ThreadPoolExecutor(2) as pool:
  failed=[k for k,b in zip(range(0,len(ids),800),pool.map(block,range(0,len(ids),800))) if not b]
 if failed:raise ValueError('retry missing blocks '+str(failed))
