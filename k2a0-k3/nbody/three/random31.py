from fit import *
from pathlib import Path
def trial(j):
 i,s=j;f=f'{i}_31_{s}'
 while not Path('w'+f).exists():time.sleep(1)
 w=np.loadtxt('w'+f)[:,2];d=np.load('b'+f+'.npz');M=Model(i,31)
 for index in np.random.default_rng(931+i+s).choice(len(w),4,p=w):
  m,o=M.pars(d['X'][index]);out=np.zeros(3)
  flag=fn(31,m,o,M.ts,0,out,o[:,0].min()/48,100000.)
  with open('random31.csv','a') as file:print(i,s,index,flag,*out,sep=',',file=file)
if __name__=='__main__':
 from multiprocessing import Pool
 with Pool(3) as p:p.map(trial,[(i,s) for s in [11,22,33] for i in range(3)])
