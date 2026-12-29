from effects import *
def fine(job):
 k,j,i=job;M=Model(k);x=np.load('chain%d_%d.npy'%(k,j))[i,:-1].copy()
 a=M.evaluate(x,h=M.h/2);b=M.evaluate(x,h=M.h/4)
 return [k,j,i,a if a!=None else -1e9,b if b!=None else -1e9]
if __name__=='__main__':
 jobs=[(int(k),int(j),int(i)) for k,j,i in np.loadtxt('effect')[:,:3]]
 with Pool(5) as pool:
  for row in pool.imap(fine,jobs):print(*row,flush=True)
