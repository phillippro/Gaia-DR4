"""An extreme resource check and a weak-secondary diagnostic for the two-year planning problem."""
from simulate import *
from posterior import quant
def main():
 banks['all']=np.arange(len(times))
 tasks=[('deep','all',len(times),s,3,0.,0.,256,12000,482) for s in [1,3,5]]
 execute(tasks,'all_nights.csv',2)
 a=sample('deep','double');w=weight(a)
 v=np.load('cache/deep_double.npy',mmap_mode='r')
 vv=np.ptp(v,axis=2).min(axis=1)
 out=[]
 for lim in [1,3,5,10,20]:
  out.append(dict(threshold_ms=lim,less_variation_fraction=w@(vv<lim)))
 pd.DataFrame(out).to_csv('tables/secondary.csv',index=False)
 print(out)
 table=[]
 for k in names:
  a=sample('deep',k);w=weight(a)
  v=np.load('cache/deep_'+k+'.npy',mmap_mode='r')
  ix=banks['span'][:12];e=ix[np.argmin(times[ix])]
  for j in ix[np.argsort(times[ix])]:
   y=(v[:,:,j]-v[:,:,e]).sum(axis=1)
   q=quant(y,w)
   table.append(dict(model=k,night=j,date=NIGHTS.date[j],utc=NIGHTS.utc[j],local=NIGHTS.local[j],jyear=times[j],altitude=NIGHTS.altitude[j],
       change16=q[0],change50=q[1],change84=q[2],p_negative=w@(y<0)))
 pd.DataFrame(table).to_csv('tables/plan.csv',index=False)
if __name__=='__main__':main()
