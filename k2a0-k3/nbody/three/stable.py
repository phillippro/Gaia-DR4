from fit import *
from pathlib import Path
def test(j):
 i,k,s=j;name=f'b{i}_{k}_{s}'
 while not Path(name+'.npz').exists():time.sleep(2)
 time.sleep(.3)
 M=Model(i,k);d=np.load(name+'.npz');index=d['L'].argmax();m,o=M.pars(d['X'][index])
 for den in [32,64]:
  out=np.zeros(3);h=o[:,0].min()/den
  flag=fn(k,m,o,M.ts,0,out,h,100000.)
  with open('stability.csv','a') as f:print(i,k,s,index,den,flag,*out,sep=',',file=f,flush=True)
  if den==32 and flag==0 and out[1]<1e-4 and s!=11:break
if __name__=='__main__':
 from multiprocessing import Pool
 with Pool(5) as pool:pool.map(test,[(i,k,s) for s in [11,22,33] for k in [3,22,31] for i in [0,2,1]],chunksize=1)
