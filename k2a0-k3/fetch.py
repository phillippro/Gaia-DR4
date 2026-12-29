from stellar_epoch import *
import sys,time
dest=Path('fits');dest.mkdir(exist_ok=True)
df=pd.concat([pd.read_csv(f+'.csv') for f in ['main','supp']]).sort_values('parallax',ascending=False)
if open('val.csv').read(9)=='source_id':
 df=df.merge(pd.read_csv('val.csv'),how='left').sort_values(['strict_sample','parallax'],ascending=False)
ids=[s for s in df.source_id.unique() if not (dest/f'{s}_EPOCH_ASTROMETRY.fits').exists()]
def run(x):
 try:download(('EPOCH_ASTROMETRY',x,dest));print('done',len(x),len(list(dest.glob('*.fits'))),flush=True)
 except Exception as e:print(str(e)[:105],flush=True)
n=int(sys.argv[1])
with ThreadPoolExecutor(4) as pool:list(pool.map(run,[ids[i:i+n] for i in range(0,min(len(ids),int(sys.argv[2])),n)]))
