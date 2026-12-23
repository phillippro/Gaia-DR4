from tap import tap
from pathlib import Path
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
p=pd.read_csv('parent.csv')
Path('nss').mkdir(exist_ok=True)
def run(job):
 key,suffix,ids=job
 f='nss/'+key+'.csv'
 if Path(f).is_file():return
 q=f"SELECT * FROM gaiadr4.nss_acceleration_astro{suffix} WHERE source_id IN ("+','.join(map(str,ids))+')'
 tap(q,f)
if __name__=='__main__':
 jobs=[(f'{int(a)}_{i:05d}','_supp' if a else '',d.source_id.tolist()[i:i+270]) for a,d in p.groupby('supp') for i in range(0,len(d),270)]
 with ThreadPoolExecutor(3) as e:list(e.map(run,jobs))
 x=pd.concat([pd.read_csv(f) for f in Path('nss').glob('*.csv')]);assert set(x.source_id)==set(p.source_id)
 x.to_parquet('acc_full.parquet',index=False)
