from dynamics import *
from multiprocessing import Pool
def go(k,N):
 rng=np.random.default_rng(257+k);q=np.load('physical%d.npz'%k)['q']
 with Pool(4) as pool:out=pool.map(test,[(i,q[i],rng.normal(.804,.015),100) for i in rng.choice(len(q),N,replace=False)],chunksize=1)
 d=pd.DataFrame(out,columns=['index','Mstar','outcome','years','max_da','energy_error'])
 print(k,d.outcome.value_counts(),d.years.median(),d.energy_error.max(),flush=True)
 d.to_csv(f'integrations{k}.csv',index=False)
if __name__=='__main__':
 for k,N in [(41,1000),(12,1000),(0,100)]:go(k,N)
