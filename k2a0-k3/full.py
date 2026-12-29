from search import *
import time,concurrent.futures as cf
def work(f):
 sid=Path(f).name.split('_')[0];out=Path('res/'+sid+'.result')
 if out.exists():return
 try:
  z=fit(f,499)
  pd.DataFrame([z]).to_csv(out.with_suffix('.new'),index=False)
  out.with_suffix('.new').replace(out)
 except Exception as ex:print(f,repr(ex),flush=True)
if __name__=='__main__':
 seen=set()
 with cf.ProcessPoolExecutor(3) as pool:
  while True:
   files=sorted(set(glob.glob('fits/*.fits'))-seen,reverse=True)
   list(pool.map(work,files,chunksize=3));seen.update(files)
   print('seen',len(seen),flush=True)
   if len(seen)>=1102 or len(sys.argv)==1:break
   time.sleep(6)
