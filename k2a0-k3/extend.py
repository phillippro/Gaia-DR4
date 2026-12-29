from direct import *
# Differential evolution within each complementary ensemble, on random blocks.
class Block(emcee.moves.RedBlueMove):
 def get_proposal(self,s,c,random):
  c=np.concatenate(c,axis=0);N=len(s);q=s.copy()
  ids=random.randint(len(c),size=N);j=(ids+random.randint(1,len(c),size=N))%len(c)
  if s.shape[1]==25:sl=random.choice(5)
  else:sl=random.choice([0,1,4])
  idx=[list(range(7)),list(range(7,14)),list(range(16,23)),list(range(16,23)),[14,15,s.shape[1]-2,s.shape[1]-1]][sl]
  q[:,idx]+=2.38/np.sqrt(2*len(idx))*(c[ids][:,idx]-c[j][:,idx])+random.normal(0,.0001,(N,len(idx)))
  if s.shape[1]==25:
   for l in [18,21,22]:q[:,l]%=1
  return q,np.zeros(N)
if __name__=='__main__':
 k=int(sys.argv[1]);init(k);np.random.seed(112+k)
 x=np.load('mcmc%d.npz'%k)['x'][-1]
 sa=emcee.EnsembleSampler(len(x),x.shape[1],logpost,vectorize=True,moves=[(Block(),.85),(emcee.moves.DEMove(),.15)])
 for j in range(6):
  st=sa.run_mcmc(x if not j else None,250)
  print(k,j,sa.acceptance_fraction.mean(),np.median(physical(st.coords)[:,16:18],0),flush=True)
 np.savez_compressed('long%d.npz'%k,x=sa.get_chain(),lp=sa.get_log_prob())
