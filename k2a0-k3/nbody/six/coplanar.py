from model import *
M=Model(32)
x=np.load('aligned32.npy');o=M.O
print(x,flush=True)
x[o+18:]=[3.896,.04,2,.19,-.2,2.65]
x[4]=np.log(.002)
M.lo[-6]=3.895;M.hi[-6]=3.897
M.lo[-3]=.13;M.hi[-3]=.25;M.lo[-2]=-.5;M.hi[-2]=.1;M.lo[-1]=2.5;M.hi[-1]=3.1;M.hi[-5]=.12
x=M.optimize(x,16);M=Model(32)
print(x,M.score(x),M.evaluate(x,h=.07),flush=True)
np.save('coplanar',x)
from multiprocessing import Pool
def work(h):
 v=M.sim(x,h,100000);print(h,v,flush=True)
 np.savetxt('runs/32_-3_0_%g_100000.txt'%h,[[32,-3,0,h,100000,*v,0]])
with Pool(2) as pool:pool.map(work,[.185,.115])
