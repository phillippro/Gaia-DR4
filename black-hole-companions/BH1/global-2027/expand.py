from bank import *
if __name__=='__main__':
 with mp.Pool(5) as pool:
  for seed in [190,322,612,716]:
   q=grid(seed,10)[-1024:]
   v=np.array(pool.map(one,q,chunksize=8))
   np.savez_compressed('bank%d.npz'%seed,q=q,v=v)
   print(seed,np.isfinite(v[:,0]).sum(),flush=True)
