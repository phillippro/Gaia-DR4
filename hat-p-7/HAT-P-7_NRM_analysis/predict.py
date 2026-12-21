import numpy as np,pandas as pd
from astropy.time import Time
m,i,p,e,a,ms,M,w,o,star=pd.read_csv('KPF_posterior.csv').values.T
i=np.radians(i)
def sky(date):
 L=M+(Time(date).jyear-2017.5)*2*np.pi/p;E=L+.85*e*np.sign(np.sin(L))
 for _ in range(14):E-=(E-e*np.sin(E)-L)/(1-e*np.cos(E))
 X=-a*2.975*(np.cos(E)-e);Y=-a*2.975*np.sqrt(1-e**2)*np.sin(E)
 u=X*np.cos(w)-Y*np.sin(w);v=(X*np.sin(w)+Y*np.cos(w))*np.cos(i)
 east=u*np.sin(o)+v*np.cos(o);north=u*np.cos(o)-v*np.sin(o)
 return east,north,np.hypot(east,north),np.degrees(np.arctan2(east,north))%360
t=[]
for line in open('dwarf'):
 s=line.split()
 if len(s)==32 and s[0].startswith(('K','M','G')):
  try:t.append([float(s[k]) for k in [30,21,22,20,23]])
  except:pass
t=np.array(sorted(t));print(t[:3],t[-1])
j,k,h,l=[np.interp(m/1047.35,t[:,0],z,left=np.nan) for z in t.T[1:]]
dm=5*np.log10(100/2.975)
def dmag(z):return 2.5*np.log10(10**(.4*(z+dm))-1)
mag=dict(J=dmag(j-9.555),H=dmag(k+h-9.344),K=dmag(k-9.334),L=dmag(k-l-9.275))
def q(x):return np.nanpercentile(x,[16,50,84])
dates='2009-08-06 2009-11-02 2011-08-12 2012-07-07 2012-07-27 2012-08-14 2013-05-31 2013-06-22 2014-06-09 2014-07-12 2014-08-13 2014-10-03'.split()
if __name__=='__main__':
 print([(b,q(x),np.mean(np.isnan(x))) for b,x in mag.items()]);rows=[]
 for d in dates:
  x,y,r,pa=sky(d);rows.append([d,*q(x),*q(y),*q(r),*q((pa-60)%360+60)])
  print(d,*np.round(rows[-1][1:],1))
 pd.DataFrame(rows,columns=['date']+[k+"_"+str(n) for k in ['E_mas','N_mas','rho_mas','PA_deg'] for n in [16,50,84]]).to_csv('sky.csv',index=False)
 x,y,r,pa=sky('2014-08-13');lim=np.interp(r,[15,20,30,40,160],[2.90,3.63,4.56,4.81,4.81],left=-100,right=-100)
 print('frac',np.mean(lim>0),[(z,(mag['K']+z<lim).mean()) for z in [-.4,0,.4]],q(m[mag['K']>=lim]))
