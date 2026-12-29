from model import *
from multiprocessing import Pool
def test(job):
 k,seed,step,h,yr=job;M=Model(k)
 x=np.load('init%d.npz'%k)['x'] if seed==-1 else np.load('chain%d_%d.npy'%(k,seed))[step,:-1].copy()
 start=time.time();f,t,e,a=M.sim(x,h,yr)
 row=[k,seed,step,h,yr,f,t,e,a,time.time()-start]
 print(*row,flush=True)
 np.savetxt('runs/%d_%d_%d_%g_%d.txt'%job,[row])
def produce(sel,workers):
 os.makedirs('runs',exist_ok=True)
 with Pool(workers) as pool:pool.map(test,sel,chunksize=1)
if __name__=='__main__':
 produce([(k,-1,0,h,100000) for k,h in [(32,.2),(23,.2),(33,.13),(31,.25),(22,.6),(3,.8)]],3)
