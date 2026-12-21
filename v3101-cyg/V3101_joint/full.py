import glob,re,numpy as np,pandas as pd,emcee,sys
from scipy.interpolate import RegularGridInterpolator as RGI
from astropy.io import fits
from scipy.optimize import least_squares
mode=sys.argv[1] if len(sys.argv)>1 else 'full'
np.random.seed(117 if mode=='replica' else 16069)
a=pd.read_csv('gaia_phot.csv');q=a[a.g_obs_time<3479].copy()
q['state']=pd.cut(q.g_obs_time,[0,2200,3000,3479])
g=q.groupby('state',observed=True)[['g_mag','bp_mag','rp_mag']].median().values
p=pd.read_csv('ps.csv').iloc[0]
obs=np.r_[[p[k+'MeanPSFMag'] for k in 'grizy'],g.flatten()]
err=np.r_[.06,.12,.06,.08,.09,np.tile([.04,.055,.055],3)]
ir=next(line.split() for line in open('ukidss.tsv') if line.startswith('J210404.68'))
obs=np.r_[obs,np.array(ir[4:10:2],float)]
err=np.r_[err,.09,.10,.11]
if mode=='earlyIR':err[8:14]=1e4
if mode=='noGaiaPhot':err[5:14]=1e4
if mode=='noPS':err[:5]=1e4
print(mode,g,flush=True)
b=np.loadtxt('models',skiprows=2).reshape(5,59,50)
da=RGI((b[:,0,1],b[0,:,0]),b[:,:,[2,30,31,32,33,34,38,39,40,14,15,16]])
w=np.arange(1133.,1431.,6.)
def read(f):
 d=fits.getdata(f);x,y,e,j=[d[s].flatten() for s in ('WAVELENGTH','FLUX','ERROR','DQ')]
 keep=(j==0)&(e>0)&np.isfinite(y)
 return np.array([np.mean(y[k])*1e14 if (k:=(keep&(abs(x-l)<3))).sum()>150 else np.nan for l in w])
F=np.array([np.nanmean([read(f) for f in sorted(glob.glob('mle8z0%d*sum.fits'%n))],axis=0) for n in [1,4]])
mask=np.isfinite(F).all(0)
for l,h in [(1175,6),(1216,10),(1241,7),(1261,4),(1304,7),(1335,5),(1398,8)]:mask &= abs(w-l)>h
if mode=='trim':mask &= (w>1142)&(w<1375)&(abs(w-1216)>15)
if mode=='red':mask &= w>1225
if mode=='wide':mask &= abs(w-1216)>30
if mode=='sep':F[1]=np.nan
if mode=='nov':F[0]=np.nan
def grid(t,g):
 ar=np.array(re.findall('<TD>(.*?)</TD><TD>(.*?)</TD>',open(f'grid/{t}_{g:g}.xml').read()),float)
 return np.interp(w[:,None]+np.linspace(-2.9,2.9,25),*ar.T).mean(1)
T=np.arange(13000,18501,500);G=np.arange(7.25,8.51,.25)
uv=RGI((T,G),np.log([[grid(t,g) for g in G] for t in T]))
x=1e4/w;z=np.maximum(x-5.9,0)
A=3.1*(1.752-.316*x-.104/((x-4.67)**2+.341)-.04473*z*z-.009779*z**3)-3.09+1.825*x+1.206/((x-4.62)**2+.263)+.213*z*z+.1207*z**3
ii=x>8;z=x[ii]-8;A[ii]=3.1*(-1.073-.628*z+.137*z*z-.070*z**3)+13.67+4.257*z-.42*z*z+.374*z**3
cat=pd.read_csv('d4.csv').iloc[0];pl=cat.parallax-(0 if mode=='uncorrected' else cat.tentative_parallax_bias)
lam=np.r_[481,617,752,866,962,630,510,775,1248,1631,2201]
ext=np.r_[3.61,2.59,1.91,1.50,1.25,2.65,3.28,2.02,.87,.55,.35]
# approximate AB - Vega offsets for Gaia
off=np.r_[np.zeros(5),.105,.015,.355,.938,1.379,1.9]
idx=np.r_[0:8,5:8,5:8,8:11];grp=np.repeat(np.arange(5),[5,3,3,3,3])
# logg, Tq, T1,T2, UV floors, reddening, parallax, calibration, Tdisk, disk flux at 630 nm in AB=18 units, radius factor
start=[7.70,7100,15500,15100,.3,.25,.011,pl,1,6000,.4,.5,.6,.8,.2,1450,1]
# The last three parameters are IR continuum amplitude, donor temperature and scale at fixed log g.
lo=[7.251,4500,13001,13001,0,0,0,9,.75,3500,0,0,0,0,0,800,.80]
hi=[8.49,11000,18499,18499,2,2,.05,9.5,1.25,14000,3,3,3,3,3,2300,1.2]
def calc(P,out=False):
 lg,t,t1,t2,c1,c2,eb,pi,cal,td,*_=P.T
 m=da((lg,t));M=m[:,0];rr=P[:,-1]
 R=np.sqrt(1.327164e26*M/10**lg)*rr
 M=M*rr**2
 f=np.exp(uv((np.c_[t1,t2],np.c_[lg,lg])))*(1e14*cal*(R*pi/3.085678e21)**2)[:,None,None]*10**(-.4*eb[:,None,None]*A)+np.c_[c1,c2][:,:,None]
 wd=10**(-.4*(m[:,1:]+5*np.log10(100/pi[:,None])+off-18))*rr[:,None]**2
 disk=(630/lam)**3*np.expm1(14387769/630/td[:,None])/np.expm1(14387769/lam/td[:,None])
 if mode=="power":disk=(630/lam)**((td[:,None]-8000)/3000)
 # phenomenological cool donor, fixed 0.095 solar radii
 donor=3.14159*3.97289e-16/(lam*1e-7)**3/np.expm1(14387769/lam/P[:,15,None])*(.095*6.957e10*pi[:,None]/3.085678e21)**2/(3631e-23*10**(-7.2))
 if mode=='noDonor':donor*=0
 phot=18-2.5*np.log10(wd[:,idx]+disk[:,idx]*P[:,10:15][:,grp]+donor[:,idx])-off[idx]+eb[:,None]*ext[idx]
 if out:return M,R/6.957e10,f,phot
 ef=np.hypot(.065,(.09 if mode=='loose' else .05)*F)
 u=np.nan_to_num(((f-F)/ef)[:,:,mask],nan=0).reshape(len(P),-1)
 if mode!='gauss':u=np.sign(u)*np.sqrt(4*np.log1p(u**2/3))
 if mode=='fix47':u=np.c_[u,(M-.47)/.003]
 if mode=='fix60':u=np.c_[u,(M-.60)/.003]
 return np.c_[u,(phot-obs)/err,(pi-pl)/.043,(eb-.011)/.005,(cal-1)/.04,(rr-1)/(.05 if mode!='tight' else .01)]
def prob(P):
 ok=((P>lo)&(P<hi)).all(1);v=np.full(len(P),-np.inf)
 if ok.any():v[ok]=-.5*(calc(P[ok])**2).sum(1)
 return v
if __name__=='__main__':
 fit=least_squares(lambda v:calc(v[None])[0],start,bounds=(lo,hi),x_scale='jac')
 best=fit.x;print('best',best,calc(best[None],True)[:2],2*fit.cost,len(fit.fun),flush=True)
 pd.DataFrame(dict(wave=w,sep=F[0],nov=F[1],use=mask,fit1=calc(best[None],True)[2][0,0],fit2=calc(best[None],True)[2][0,1])).to_csv(mode+'UV.csv',index=False)
 print('opt',obs,calc(best[None],True)[3],flush=True)
 n=60;pos=np.clip(best+np.random.randn(n,len(lo))*(np.array(hi)-lo)*.003,np.array(lo)+1.e-6,np.array(hi)-1.e-6)
 sam=emcee.EnsembleSampler(n,len(lo),prob,vectorize=True);sam.run_mcmc(pos,7000 if mode in ['full','replica'] else 3000)
 chain=sam.get_chain(discard=2500 if mode in ['full','replica'] else 1200,flat=True,thin=10)
 M,R=calc(chain,True)[:2];df=pd.DataFrame(np.c_[M,R,chain],columns='mass radius logg Tq Tsep Tnov Csep Cnov EBV parallax calibration Tdisk PS early mid late IR Tcool Rscale'.split())
 df.to_csv(mode+'.csv',index=False);print(sam.get_autocorr_time(tol=0));print(df.quantile([.16,.5,.84]).iloc[:,:6],sam.acceptance_fraction.mean())
