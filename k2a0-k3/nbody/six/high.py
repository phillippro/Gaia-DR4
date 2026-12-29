from model import *
from multiprocessing import Pool
def test(j):
 M=Model(32);x=np.load('coplanar.npy')
 x[4]=np.log(.017);x[0]-=.016
 # preserve first-order photocentre amplitudes when the inner mass is added
 d=np.interp(x[0],grid[:,0],grid[:,3])-np.interp(x[0]+.016,grid[:,0],grid[:,3])
 x[5:7]+=d
 x[-3]=.21;x[-4]=(j+.5)*2*pi/6
 M.lo[4]=np.log(.010);M.hi[4]=np.log(.045)
 M.lo[-6]=3.889;M.hi[-6]=3.903
 M.lo[-3]=.14;M.hi[-3]=.32;M.lo[-2]=-.5;M.hi[-2]=.5;M.lo[-1]=2.5;M.hi[-1]=3.1;M.hi[-5]=.20
 M.h=.09
 x=M.optimize(x,16);M=Model(32)
 p=M.evaluate(x,h=.045)
 print('mode',j,p,x[-6],np.exp(x[4])*1047.35,flush=True)
 np.save('high%d'%j,x)
 if p is None:return
 v=M.sim(x,.14,100000)
 print('high',j,v,flush=True)
 np.savetxt('runs/32_-5_%d_0.14_100000.txt'%j,[[32,-5,j,.14,100000,*v,0]])
if __name__=='__main__':
 with Pool(6) as pool:pool.map(test,range(6))
