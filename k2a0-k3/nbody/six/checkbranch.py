from stable import *
def evaluate(j):
 M=Model(32);M.h=.09
 a=np.load('chain32_%d.npy'%j)
 print('posterior',j,np.percentile(1047.35*np.exp(a[3000:,4]),[16,50,84]),np.percentile(a[3000:,28],[16,50,84]),flush=True)
 for i in [3500,4500,5500]:
  test((32,j,i,.14,100000))
if __name__=='__main__':
 with Pool(2) as p:p.map(evaluate,[4,5])
