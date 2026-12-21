from base import *
import pickle
def atmos():
 if Path('atmos.pkl').exists():return pickle.load(open('atmos.pkl','rb'))
 out=[]
 for sub in ['ckp00','ckm05']:
  os.chdir(sub)
  out.append([ns['grid'](list(range(4250,5501,250)),'g25'),ns['grid'](list(range(5000,8001,250)),'g40')])
  os.chdir(A)
 pickle.dump(out,open('atmos.pkl','wb'));return out
grids=atmos()
def grid1(fl):
 d=pd.read_csv(fl+'.csv.gz',float_precision='round_trip');d=d.loc[(d.eep>=310)&(d.eep<=690)&(d.age.between(8.89,10.01))]
 grid=d.pivot(index='age',columns='eep',values=['m','t','r','l','g']).to_numpy().reshape(-1,5,381).transpose(0,2,1)
 return grid
gr0=grid1('p0.00');gr25=grid1('m0.25')
def interp(g,t,j):
 a=(t-8.9)*20;i=int(a);f=a-i;k=int(j)-310;b=j-k-310
 return ((1-f)*g[i,k]+f*g[i+1,k])*(1-b)+((1-f)*g[i,k+1]+f*g[i+1,k+1])*b
def spec(G,T,E):
 r=(T-G.grid[0][0])*.004;j=int(r);f=r-j
 a=100*E-5;k=int(a);b=a-k;u=G.values
 return ((1-b)*u[j,k]+b*u[j,k+1])*(1-f)+((1-b)*u[j+1,k]+b*u[j+1,k+1])*f
data=np.load('orbit.npz');sel=[4,7,10];goal=data['q'][sel];cov=data['prop'][np.ix_(sel,sel)];W=np.linalg.inv(np.linalg.cholesky(cov))
from rc_calibration import calibration,stars
dev,_,mode=calibration(stars[stars.sep_deg<3],.03,.075,0)
def cal(z,c):
 if c=='rc':return np.sign(z-mode)*np.sqrt(max(0.,dev(z)))
 if c=='qso':return (z+.01736161)/.0257023
 if c=='free':return 0.
def singlecase(fe,scenario,calib,uvfit=False,tight=False,atm=None,detail=False,unequal=False,syst=False):
 atm=fe if atm is None else atm
 gs=gr0+(gr25-gr0)*(-fe/.25)
 s1,s2=[type(grids[0][j])(grids[0][j].grid,grids[0][j].values+(grids[1][j].values-grids[0][j].values)*(-atm/.5)) for j in (0,1)]
 n={'dark':0,'msms':2,'mix':1}[scenario]
 def obj(p,meta=False):
  age,j,eb,pi,z=p[:5]; m,t,r,l,g=interp(gs,age,j)
  if n:
   m3,t3,r3,l3,g3=interp(gs,age,p[5])
  else:m3,t3,r3,l3,g3=0.,6000.,0.,0.,0.
  mx=p[-3 if syst else -1] if n<2 else 0.
  m4,t4,r4,l4,g4=interp(gs,age,p[6]) if unequal else (m3,t3,r3,l3,g3)
  if syst:t+=p[-2]*90;t3+=p[-1]*90;t4+=p[-1]*90
  m2=m3+m4+mx if unequal else n*m3+mx;B=m2/(m+m2)
  t1c=np.clip(t,4250.,5499.99);t3c=np.clip(t3,5000.,7999.99)
  f1=spec(s1,t1c,eb)*r*r;f2=spec(s2,t3c,eb)*n*r3**2
  if unequal:f2=.5*f2+spec(s2,np.clip(t4,5000.,7999.99),eb)*r4*r4
  f=f2[0]/f1[0];dyn=pi*(1-f/(1+f)/B);h=m2*B**2;observ=np.array([pi+z,dyn,h])
  flux=(f1+f2)*(2.25461e-11*pi)**2;uv=flux[-1]*3631e6
  geo=W@(observ-goal);phot=(mobs[:6]+2.5*np.log10(flux[:6]))/sig[:6]
  prior=np.array([(t-4984)/25,(g-2.63)/.05]) if tight else np.array([(t-4880)/120,(g-2.54)/.14])
  out=np.r_[geo,phot,prior,cal(z,calib),(uv-14.12)/2.38 if uvfit else 0.,(t1c-t)/.5,(t3c-t3)/.5]
  if unequal:out=np.r_[out,(t4-np.clip(t4,5000.,7999.99))/.5]
  if syst:out=np.r_[out,p[-2:]]
  if not meta:return out
  return dict(scenario=scenario,unequal=unequal,sys=syst,cal=calib,uvfit=uvfit,metal=fe,atm=atm,tight=tight,score=out@out,agegyr=10**(age-9),eep1=j,eep2=p[5] if n else 0,t=t,g=g,r=r,m1=m,m2=m2,m_ms=m3,m_dark=mx,t_ms=t3 if n else 0,r_ms=r3,lg_ms=g3,m4=m4,t4=t4,r4=r4,lum=l3+l4 if unequal else n*l3,f=f,eb=eb,pi=pi,z=z,UV=uv,dyn=dyn,H=h,C_geo=geo@geo,C_phot=phot@phot,C_star=prior@prior,C_cal=cal(z,calib)**2,C_uv=out[12]**2,C_pen=out[13:]@out[13:],e4=p[6] if unequal else 0,p1=p[-2] if syst else 0,p2=p[-1] if syst else 0)
 def seeds():
  for j in [521,635,661]:
   for a,e2 in ([(9.5,395),(9.4,420),(9.55,445),(9.33,384),(9.05,343),(9.15,350),(9.25,360),(9.51,405),(9.45,392),(9.58,438),(9.3,365)] if n else [(9.25,0),(9.55,0),(9.05,0),(9.17,0),(9.31,0),(9.01,0)]):
    yield [a,j,.45,.71 if n else .56,-.08 if n else .05]+([e2] if n else [])+([1.45 if n else 3.05] if n<2 else []),j
 new=[]
 for x,j in seeds():
  lo=[8.96,493 if j<600 else 620,.18,.4,-.25]+([331] if n else [])+([.4] if n<2 else [])
  hi=[9.94,560 if j<600 else 688,.72,.85,.18]+([453] if n else [])+([4.5] if n<2 else [])
  if unequal:x.append(max(333,x[5]-9));lo.append(331);hi.append(453)
  if syst: x.extend([0.,0.]);lo.extend([-4,-4]);hi.extend([4,4])
  res=least_squares(obj,x,bounds=(lo,hi),x_scale='jac',max_nfev=180)
  new.append(obj(res.x,True))
 if detail:return pd.DataFrame(new)
 return min(new,key=lambda a:a['score'])
