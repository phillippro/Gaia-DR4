from rv import *
import emcee
np.random.seed(480)
import sys
for red,split in [(.22,False),(0,False),(.45,True)]:
 if len(sys.argv)>1 and float(sys.argv[1])!=red:continue
 t,y,W,X=data(red,split)
 Y=W@y
 def lp(Z):
  K,p,e,w,m=Z.T
  good=(K>0)&(K<2)&(p>620)&(p<680)&(e>0)&(e<.85)&(abs(w)<np.pi)&(abs(m)<np.pi)
  out=np.full(len(Z),-np.inf)
  k,p,e,w,m=Z[good].T[:,:,None]
  v=k*orbit(t,p,e,w,m)[2]
  out[good]=-.5*np.sum((Y-v@W.T)**2,axis=1)+2*np.log(1-e.ravel())
  return out
 init=np.array([.5,648,.48,.35,2])+np.random.randn(36,5)*[.05,2,.09,.18,.1]
 sampler=emcee.EnsembleSampler(36,5,lp,vectorize=True)
 sampler.run_mcmc(init,4200)
 s=sampler.get_chain(discard=1200,thin=6,flat=True)
 print(red,np.percentile(s,[16,50,84],axis=0),sampler.get_autocorr_time(quiet=True),flush=True)
 np.save('RV'+str(red),s)
