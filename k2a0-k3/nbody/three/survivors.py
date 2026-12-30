from fit import *
import pandas as pd
from multiprocessing import Pool
def refine(j):
 i,s,id=j
 z=np.load(f'b{i}_31_{s}.npz');M=Model(i,31);m,o=M.pars(z['X'][id]);out=np.zeros(3)
 flag=fn(31,m,o,M.ts,0,out,o[:,0].min()/96,100000.)
 return [i,s,id,flag,*out]
if __name__=='__main__':
 q=pd.read_csv('random31.csv',header=None)
 with Pool(2) as p:pd.DataFrame(p.map(refine,q[q[3]==0].iloc[:,:3].values.tolist())).to_csv('refined31.csv',index=False,header=False)
