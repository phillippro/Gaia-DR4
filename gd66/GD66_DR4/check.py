exec(open('analyze.py').read().split('for p in [4.5')[0])
exec('def design'+open('analyze.py').read().split('def design')[1].split('def test')[0])
from scipy.stats import chi2
from scipy.stats import ncf
rows=[]
for p,m in [(4.5,2.18),(5.39,2.19),(5.69,2.19),(5.69,2.36),(5.69,2.53),(5.99,2.53),(5.99,2.19),(6.29,2.02)]:
 a=stats(p);Z=a['Z'];b=a['b'];var=a['var'];df=a['df'];r=a['r'];k=angle(p,m) if p!=4.5 else 3.8*plx/499.00478
 def obj(v):
  u=Z@(design(v)*k)
  return u@u
 l=differential_evolution(obj,[(-np.pi,np.pi)]*2+[(-3,3)],seed=123,tol=1e-10)
 # Berger-Boos bound, noise variance 99.5% one-sided
 nc=l.fun/var
 pmax=ncf.cdf(a['F'],4,df,nc*chi2.ppf(.005,df)/df)+.005
 Q=np.linalg.qr(Z)[0]
 noise=np.random.default_rng(10).choice([-1.,1.],(50000,n))*(r/np.sqrt(np.diag(a['Q']@a['Q'].T)*(-1)+1))
 power=np.sum((noise@Q+(Z@(design(l.x)*k))@Q)**2,axis=1)
 row=dict(P=p,m=mass(p,k),k=k,m95=mass(p,a['u']),least_power_p=pmax,approx_p=ncf.cdf(a['F'],4,df,nc),wild_p=np.mean(power<=np.sum((r@Q)**2)),worst_snr=np.sqrt(nc))
 print(row);rows.append(row)
pd.DataFrame(rows).to_csv('checks.csv',index=False)
