import numpy as np,csv
from scipy.optimize import least_squares
from numpy import pi,sin,cos,sqrt
C=299792458.
def model(t,x,rate=0,lt=True):
 p,tp,e,w,K=x
 M=2*pi*(t-tp)/p
 E=M+0.85*e*np.sign(sin(M))
 for _ in range(10): E-=(E-e*sin(E)-M)/(1-e*cos(E))
 f=np.arctan2(sqrt(1-e**2)*sin(E),cos(E)-e)
 w=w+rate*t/365.25
 v=K*(cos(f+w)+e*cos(w))
 if lt:v+=K*K/C*sin(f+w)**2*(1+e*cos(f))
 return v
def project(t,x,rate,err,Z):
 v=(model(t,x,rate*0.01)-model(t,x,-rate*0.01))*50
 J=np.array([(model(t,x+h)-model(t,x-h))/2 for h in np.diag([x[0]*1e-9,x[0]*1e-7,1e-7,1e-7,.01])]).T
 A=np.column_stack([J,Z])/np.asarray(err).reshape(-1,1)
 b=v/err
 return (b-A@np.linalg.lstsq(A,b,rcond=None)[0])*err
rvs=np.loadtxt('bh1.dat',dtype=str)
t,y,err=rvs[:,:3].astype(float).T
t-=2459986.5
y*=1000;err*=1000
names,j=np.unique(rvs[:,3],return_inverse=True)
Z=np.eye(len(names))[j];esp=rvs[:,3]=='ESPRESSO'
start=np.r_[185.39,0,.4323,np.deg2rad(16.51),65500,np.full(len(names),48379.)]
R=.661/206265
for lt in [False,True]:
 def residual(x,rate=0):return (model(t,x[:5],rate,lt)+Z@x[5:]-y)/err
 fit=least_squares(residual,start,x_scale='jac',ftol=1e-12)
 x=fit.x
 gr=least_squares(residual,x,args=(R,),x_scale='jac',ftol=1e-12)
 print(lt,x[:5],2*fit.cost,2*(fit.cost-gr.cost),np.std(fit.fun[esp]*err[esp]),np.linalg.norm(project(t,x[:5],R,err,Z)/err))
np.savetxt('BH1_fit.csv',np.c_[t+2459986.5,j,y,err,-fit.fun*err,-gr.fun*err],delimiter=',',header='HJD,index,RV_ms,error_ms,resid_noSP_ms,resid_SP_ms; index='+str(list(map(str,names))))
rng=np.random.default_rng(20261219)
out=open('forecast.csv','w');writer=csv.writer(out)
writer.writerow('name years N K_kms advance_arcsec_yr Einstein_pp_ms rms16 rms50 rms84 SNR_5ms sigma_5sig_ms'.split())
for r in csv.DictReader(open('orbits.csv')):
 name=r['gaia_black_hole_name']
 p,e,i,w,m,b=map(float,[r[k] for k in 'period eccentricity inclination arg_periastron m1 m2'.split()])
 a=((m+b)*(p/365.25)**2)**(1/3)
 K=1000*float(r['semi_amplitude_primary']) if r['semi_amplitude_primary'] else 2*pi*a*149597870700/(86400*p)*b/(m+b)*sin(np.deg2rad(i))/sqrt(1-e*e)
 rate=6*pi*9.871e-9*(m+b)/a/(1-e*e)*365.25/p
 pp=2*2.959*b*(1+b/(m+b))*e/a/(1-e*e)
 for years in [5,10,15]:
  N=10*years
  vals=[]
  for _ in range(200):
   t=rng.uniform(-years/2,years/2,N)*365.25
   x=np.array([p,rng.uniform(0,p),e,np.deg2rad(w),K])
   d=project(t,x,rate,1.,np.ones(N))
   vals.append(sqrt(np.mean(d*d)))
  q=np.percentile(vals,[16,50,84])
  row=[name,years,N,K/1000,rate*206265,pp,*q,q[1]*sqrt(N)/5,q[1]*sqrt(N)/5]
  writer.writerow(row)
  if name in ['Gaia-BH22','Gaia-BH16','Gaia-BH4','Gaia-BH1','Gaia-BH11']: print(name,years,np.round(row[3:],4))
out.close()
