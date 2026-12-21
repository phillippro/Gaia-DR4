import pandas as pd,glob,os
from tap import fetch
import concurrent.futures as cf
os.makedirs('meta',exist_ok=True)
def run(task):
 k,part=task
 query="SELECT obs_id, target_name,obs_release_date,em_min,em_max,t_exptime "+(",observing_mode " if k=='j' else "")+"FROM ivoa.obscore WHERE calib_level=2 AND obs_id in ("+','.join("'"+val+"'" for val in part)+")"
 fetch(k,query,'meta/'+k+part[0]+'.csv')
old=set()
for f in glob.glob('meta/*.csv'):old.update(pd.read_csv(f).obs_id)
jobs=[]
for k in 'hj':
 vals=set()
 for name in ['pairs','acc_search','orbit_search']:
  a=pd.read_csv('result/'+name+'.csv')
  a=a[(a.mission==k)&a['pass']]
  vals.update(a.obs_id)
 vals=sorted(vals-old)
 for i in range(0,len(vals),95):jobs.append((k,vals[i:i+95]))
with cf.ThreadPoolExecutor(3) as ex:list(ex.map(run,jobs))
