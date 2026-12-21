import full as f
from full import np,pd,emcee,mode,obs,err,grp
from scipy.special import log_ndtr,ndtr
from scipy.optimize import least_squares
# Integrate out the five continuum amplitudes using quadrature on [0,3].
nodes,weights=np.polynomial.legendre.leggauss(64)
amp=(nodes+1)*1.5
from scipy.special import logsumexp
def expand(x,level):
 return np.c_[x[:,:10],np.full((len(x),5),level),x[:,10:]]
def logp(x):
 valid=((x>lo)&(x<hi)).all(1);p=np.full(len(x),-np.inf)
 if not valid.any():return p
 y=x[valid];Y=expand(y,0)
 a=f.calc(Y);n=a.shape[1]-len(obs)-4
 like=-.5*(np.sum(a[:,:n]**2,axis=1)+np.sum(a[:,-4:]**2,axis=1))
 mag=a[:,n:-4]*err+obs
 disc=(630/f.lam)**3*np.expm1(14387769/630/y[:,9,None])/np.expm1(14387769/f.lam/y[:,9,None])
 ratio=disc[:,f.idx]*10**(.4*(mag+f.off[f.idx]-y[:,6,None]*f.ext[f.idx]-18))
 for k in range(5):
  i=grp==k
  r=mag[:,i,None]-obs[i,None]-2.5*np.log10(1+ratio[:,i,None]*amp)
  like+=logsumexp(-.5*np.sum((r/err[i,None])**2,axis=1),axis=1,b=weights/2)
 p[valid]=like
 return p
sel=np.r_[0:10,15:17];lo=np.array(f.lo)[sel];hi=np.array(f.hi)[sel]
df=pd.concat([pd.read_csv(m+'.csv') for m in ['full','replica']])
x=df.iloc[:,sel+2].sample(n=48,random_state=3).values
sam=emcee.EnsembleSampler(48,12,logp,vectorize=True,moves=[(emcee.moves.DEMove(),0.8),(emcee.moves.DESnookerMove(),0.2)])
sam.run_mcmc(x,6000)
z=sam.get_chain(discard=1500,flat=True,thin=5)
M,R=f.calc(expand(z,0),True)[:2]
out=pd.DataFrame(np.c_[M,R,z],columns=['mass','radius']+list(df.columns[sel+2]));out.to_csv('integrated.csv',index=False)
print(sam.get_autocorr_time(tol=0));print(out.quantile([.16,.5,.84]).T)
