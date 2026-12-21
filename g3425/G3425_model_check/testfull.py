from stellar import *
from geom import group
df=pd.read_csv('expanded.csv')
sel0=df[(~df.unequal)&(~df.sys)]
baseP=data['p'][:7]
def projections(jg,scale,rvj=.01,cj=.20):
 L=np.linalg.inv(np.linalg.cholesky(np.diag((dy*scale)**2)+jg**2*(group[:,None]==group[None,:])));Q=np.linalg.qr(L@X)[0]
 MX=(np.eye(len(L))-Q@Q.T)@L
 er=np.r_[np.hypot(dv,rvj),np.hypot(cf.formal,cj)]
 Q=np.linalg.qr(np.eye(4)[np.r_[inst,[3]*4]]/er[:,None])[0]
 return MX, (np.eye(len(er))-Q@Q.T)/er
def full(s,c='rc',jitter=0.,scale=1.,useuv='pos',extra=0.,tight=False):
 MX,MV=projections(jitter,scale);vec=np.r_[vr,cf.rv];N={'msms':2,'mix':1,'dark':0}[s]
 def fgeo(p,raw,alpha):
  w,v,a=orbit(p)
  return np.r_[MX@(y-raw*pf-w*alpha),MV@(vec-v)]
 sol=least_squares(lambda p:fgeo(p,p[7],p[8]),data['p'],x_scale='jac')
 geo0=2*sol.cost
 def ncal(z):
  if c=='qso':return (z+.01736161)/np.hypot(.0257023,extra)
  return cal(z,c)
 gs=gr0+.48*(gr25-gr0)
 s1,s2=[type(grids[0][j])(grids[0][j].grid,.76*grids[0][j].values+.24*grids[1][j].values) for j in (0,1)]
 def obj(p,meta=False):
  age,j,eb,pi,z=p[:5]; m,t,r,l,g=interp(gs,age,j)
  if N:m3,t3,r3,l3,g3=interp(gs,age,p[5])
  else:m3,t3,r3,l3,g3=0.,6000.,0.,0.,0.
  mx=p[-7] if N<2 else 0.; m2=N*m3+mx;B=m2/(m+m2)
  t1c=np.clip(t,4250.,5499.99);t3c=np.clip(t3,5000.,7999.99)
  f1=spec(s1,t1c,eb)*r*r;f2=spec(s2,t3c,eb)*N*r3**2
  f=f2[0]/f1[0];dyn=pi*(1-f/(1+f)/B);h=m2*B**2
  P,e,o,la,inc,no=p[-6:];a=(h*(P/365.25)**2)**(1/3)
  K=a*2*np.pi*149597870.7*np.sin(inc)/(86400*P*np.sqrt(1-e**2))
  geo=fgeo([P,K,e,o,la,inc,no],pi+z,dyn*a)
  flux=(f1+f2)*(2.25461e-11*pi)**2;uv=flux[-1]*3631e6
  phot=(mobs[:6]+2.5*np.log10(flux[:6]))/sig[:6]
  prior=np.array([(t-4984)/25,(g-2.63)/.05]) if tight else np.array([(t-4880)/120,(g-2.54)/.14])
  uvs=(uv-14.12)/2.38
  if useuv=='pos':uvs=max(0,uvs)
  if useuv=='none':uvs=0
  out=np.r_[geo,phot,prior,ncal(z),uvs,(t1c-t)/.5,(t3c-t3)/.5]
  if not meta:return out
  return dict(scenario=s,cal=c,extra=extra,jitter=jitter,scale=scale,uvfit=useuv,tight=tight,score=out@out-geo0,agegyr=10**(age-9),eep1=j,eep2=p[5] if N else 0,t=t,g=g,r=r,m1=m,m2=m2,m_ms=m3,m_dark=mx,t_ms=t3 if N else 0,r_ms=r3,lg_ms=g3,lum=N*l3,f=f,eb=eb,pi=pi,z=z,UV=uv,dyn=dyn,H=h,C_geo=geo@geo-geo0,C_phot=phot@phot,C_star=prior@prior,C_cal=ncal(z)**2,C_uv=uvs**2,C_pen=out[-2:]@out[-2:],P=P,K=K,e=e,i=inc*180/np.pi,node=no,om=o,lam=la,alpha=dyn*a,base=geo0)
 out=[]
 def run(x):
  j=x[1];lo=[8.96,493 if j<600 else 620,.18,.4,-.28]+([331] if N else [])+([.4] if N<2 else [])+[850,.001,-1,.75,1.,4.25]
  hi=[9.94,560 if j<600 else 688,.72,.9,.18]+([453] if N else [])+([4.5] if N<2 else [])+[920,.15,4.,2.,2.,5.25]
  pars=x+baseP[[0,2,3,4,5,6]].tolist()
  ff=least_squares(obj,pars,bounds=(lo,hi),x_scale='jac',max_nfev=180,ftol=1.e-9)
  out.append(obj(ff.x,True))
 for row in sel0.query('scenario==@s').itertuples():
  run([np.log10(row.agegyr)+9,row.eep1,row.eb,row.pi,row.z]+([row.eep2] if N else [])+([row.m_dark] if N<2 else []))
 for age,j,e2 in [(9.4,522,378),(9.5,660,394),(9.4,631,385),(9.1,520,344),(9.35,640,375),(9.17,635,351),(9.0,523,341),(9.0,635,342),(9.28,525,363),(9.55,519,413)]:
  run([age,j,.45,.68 if N else .56,-.065 if N else .06]+([e2] if N else [])+([1.45 if N else 3.05] if N<2 else []))
 return min(out,key=lambda d:d['score'])
if __name__=='__main__':
 results=[]
 for calib,extra,jitter,scale,tight,u in [('rc',0,0,1,False,'pos'),('qso',0,0,1,False,'pos'),('qso',.05,.05,1.25,False,'pos'),('rc',0,0,1,False,'none'),('qso',0,0,1,False,'none'),('rc',0,0,1,True,'pos'),('qso',0,0,1,True,'pos'),('free',0,0,1,False,'pos')]:
  for s in ['mix','dark','msms']:
   d=full(s,calib,jitter,scale,u,extra,tight);results.append(d)
   print(s,calib,extra,tight,u,*[round(d[k],4) for k in ['score','m1','m2','m_ms','m_dark','t_ms','f','pi','z','UV','C_geo','C_phot','C_star','C_cal','C_uv','C_pen']],flush=True)
   pd.DataFrame(results).to_csv('full.csv',index=False)
