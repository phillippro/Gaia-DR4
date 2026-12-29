import os
os.chdir('dense')
from bank import *
if __name__=='__main__':
 q=grid(47027,11)[:6144]
 q=q[abs(np.cos(q[:,4]))<.95]
 with mp.Pool(6) as pool:v=np.array(pool.map(one,q,chunksize=8))
 ok=np.isfinite(v[:,0]);np.savez_compressed('templates.npz',q=q[ok],v=v[ok])
