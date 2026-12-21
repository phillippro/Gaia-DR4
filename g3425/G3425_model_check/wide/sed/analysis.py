import re,csv,sys
import numpy as np
from astropy.io import fits
from lxml import html,etree
from scipy.optimize import least_squares
def series(s): return s.strip('()').split(',')
al=[]
for r in csv.DictReader(open('epoch')):
 mask=np.array([v.strip()=='true' for v in series(r['used_by_agis_al'])])
 if not mask.any() or r['blended']=='true' or r['multipeak']=='true':continue
 def vec(k):return np.asarray(series(r[k]),float)[mask]
 w=vec('centroid_pos_error_al')**-2
 def avg(k):return np.average(vec(k),weights=w)
 al.append([2455197.5+(avg('obs_time_tcb')+float(r['obs_time_bary_corr']))/86400e9,avg('scan_pos_angle'),float(r['parallax_factor_al']),avg('centroid_pos_al'),1/np.sqrt(sum(w))])
ta,ang,pf,y,dy=np.array(al).T
sa,ca=np.sin(np.deg2rad(ang)),np.cos(np.deg2rad(ang))
rv=np.loadtxt('rv.csv', delimiter=',', skiprows=1)
tr,vr,dv,inst=np.array(rv).T
# Bin RV within each night/instrument to avoid pseudo-replication.
g=np.floor(tr).astype(int)*3+inst
rows=[]
for s in np.unique(g):
 m=g==s;w=dv[m]**-2;rows.append([np.average(tr[m],weights=w),np.average(vr[m],weights=w),max(1/np.sqrt(sum(w)),np.std(vr[m])/np.sqrt(sum(m))),inst[m][0]])
tr,vr,dv,inst=np.array(rows).T;inst=inst.astype(int)
tall=np.r_[ta,tr]-2457400
def orbit(p):
 P,K,e,om,lam,inc,node=p[:7];M=2*np.pi*tall/P+lam-om;E=M.copy()
 for _ in range(5):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 X=np.cos(E)-e;Y=np.sqrt(1-e**2)*np.sin(E)
 U=X*np.cos(om)-Y*np.sin(om);V=X*np.sin(om)+Y*np.cos(om)
 w=(sa*np.sin(node)+ca*np.cos(node))*U[:len(y)]+(sa*np.cos(node)-ca*np.sin(node))*np.cos(inc)*V[:len(y)]
 v=K*(U[len(y):]/(1-e*np.cos(E[len(y):]))+e*np.cos(om))
 return w,v,K*P*86400/(2*np.pi*149597870.7)*np.sqrt(1-e**2)/np.sin(inc)
print('used',len(y),len(rv),len(vr),flush=True)
from scipy.interpolate import RegularGridInterpolator
def extinction(w):
 x=10000/w;z=x-1.82
 a=np.polyval([.32999,-.77530,.01979,.72085,-.02427,-.50447,.17699,1],z);b=np.polyval([-2.09002,5.30260,-.62251,-5.38434,1.07233,2.28305,1.41338,0],z)
 m=x<1.1;a[m]=.574*x[m]**1.61;b[m]=-.527*x[m]**1.61
 m=x>=3.3;v=x[m];a[m]=1.752-.316*v-.104/((v-4.67)**2+.341);b[m]=-3.090+1.825*v+1.206/((v-4.62)**2+.263)
 return 3.1*a+b
bands=['G','Gbp','Grp','J','H','Ks','UVM2'];filters=[]
for name in bands:
 root=etree.parse(name)
 get=lambda x:float(root.xpath("//*[local-name()='PARAM' and @name='"+x+"']")[0].get('value'))
 arr=np.array([[float(c.text) for c in row][:2] for row in root.xpath("//*[local-name()='TR']")]);w,resp=arr.T
 filters.append((w,resp,get('ZeroPoint') if name!='UVM2' else 3631))
ir=next(csv.DictReader(open('ir')))
mobs=np.array([12.265138,13.028764,11.383967,*[float(ir[k+'_m']) for k in ['j','h','k']],21.026])
sig=np.array([.03,.03,.03,.038,.041,.037,.183])
gridE=np.linspace(.05,.9,86)
def grid(Ts,logg):
 out=[]
 for T in Ts:
  spec=fits.getdata(str(T));band=[]
  for w,resp,zp in filters:
   fl=np.interp(w,spec['WAVELENGTH'],spec[logg]); A=10**(-.4*gridE[:,None]*extinction(w))
   f=np.trapezoid(A*fl*w*resp,w,axis=1)/np.trapezoid(resp/w,w)*1e23/2.99792458e18
   band.append(f/zp)
  out.append(np.array(band).T)
 return RegularGridInterpolator((Ts,gridE),np.array(out))
primary=grid([4500,4750,5000,5250],'g25');secondary=grid(list(range(5500,7501,250)),'g40')
