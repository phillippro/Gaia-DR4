import numpy as np,pandas as pd,glob,sys
from scipy.optimize import least_squares
from astropy.io import fits
from pathlib import Path
cat=pd.concat([pd.read_csv(f+'.csv') for f in ['main','supp']]).merge(pd.read_csv('val.csv'),how='left').set_index('source_id')
def load(f,sid):
 out=[]
 with fits.open(f) as h:
  d=h[1].data
  assert np.all(d['source_id']==sid) and len(np.unique(d['transit_id']))==len(d)
  for r in d:
   t,a,y,s,u=[np.asarray(r[k])[1:10] for k in ['obs_time_tcb','scan_pos_angle','centroid_pos_al','centroid_pos_error_al','used_by_agis_al']]
   m=(u==1)&(s>0)&np.isfinite(a+y+s)&(t>0)
   if m.sum()<3:continue
   w=s[m].astype(float)**-2
   b=np.average(np.stack([t[m],a[m],y[m]]),axis=1,weights=w)
   out.append([(b[0]+r['obs_time_bary_corr'])/86400e9-2739.375,np.deg2rad(b[1]),b[2],w.sum()**-.5,r['parallax_factor_al']])
 z=np.array(sorted(out));return z[np.isfinite(z).all(1)].T
def orbit(t,a,P,e,T):
 M=((t-T)/P+.5)%1*2*np.pi-np.pi
 E=M+.85*e*np.sign(np.sin(M))
 for _ in range(9):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 x=np.cos(E)-e;y=np.sin(E)*np.sqrt(1-e*e)
 return np.array([x*np.sin(a),x*np.cos(a),y*np.sin(a),y*np.cos(a)]).T
def fit(f,B=199,harm=True):
 sid=int(Path(f).name.split('_')[0]);r=cat.loc[sid]
 t,a,y,s,p=load(f,sid);n=len(t)
 if n<40:raise ValueError('few visits '+str(n))
 span=np.ptp(t);w=1/np.sqrt(s*s+max(.08,r.astrometric_jitter)**2)
 base=np.array([np.sin(a),np.cos(a),p,t*np.sin(a)/365.25,t*np.cos(a)/365.25,np.sin(3*a),np.cos(3*a),np.sin(5*a),np.cos(5*a)]).T
 if not harm:base=base[:,:5]
 P=np.array([r.period,r.period2]);e=[r.eccentricity,r.eccentricity2];T=[r.t_periastron,r.t_periastron2]
 def design(v):
  return np.column_stack([base]+[orbit(t,a,P[j]/(1+v[j]*P[j]/span),v[j+2],T[j]+P[j]*v[j+4]) for j in range(2)])*w[:,None]
 def res(v):
  X=design(v);return y*w-X@np.linalg.lstsq(X,y*w,rcond=None)[0]
 v0=np.r_[0.,0.,e,0.,0.]
 b=np.minimum(.35,.3*span/P)
 opt=least_squares(res,v0,bounds=(np.r_[-b,0,0,-.3,-.3],np.r_[b,.99,.99,.3,.3]),max_nfev=320,ftol=1e-6,xtol=1e-6)
 X=design(opt.x);R=opt.fun;Q=np.linalg.svd(np.c_[X,opt.jac],full_matrices=False)[0]
 R=R-Q@(Q.T@R)
 freqs=np.arange(1/min(1500,span*.8),1/10,1/(6*span))
 ph=2*np.pi*freqs[:,None]*t
 D=np.stack([u*h*w for u in [np.sin(ph),np.cos(ph)] for h in [np.sin(a),np.cos(a)]],axis=2)
 D-=Q@(Q.T@D)
 U,S,_=np.linalg.svd(D,full_matrices=False)
 rng=np.random.default_rng(sid)
 _,g=np.unique(np.floor(t),return_inverse=True)
 Y=np.column_stack([R,R[:,None]*rng.choice([-1,1],(max(g)+1,B))[g],rng.normal(size=(n,B))])
 Y-=Q@(Q.T@Y)
 H=(U.transpose(0,2,1).reshape(-1,n)@Y).reshape(len(freqs),4,-1)
 power=np.sum(H**2,axis=1)/np.sum(Y**2,axis=0)
 k=power[:,0].argmax();peak=power[k,0];P3=1/freqs[k]
 null=power[:,B+1:].max(0)
 fp=(1+sum(null>=peak))/(B+1)
 # Fixed-frequency deletion test in the local tangent space
 Z=np.c_[Q,U[k]];keep=[]
 for j in range(max(g)+1):
  m=g!=j
  def rss(A):
   return np.sum((R[m]-A[m]@np.linalg.lstsq(A[m],R[m],rcond=None)[0])**2)
  keep.append(1-rss(Z)/rss(Q))
 # Joint optimization, third circular orbit
 def r3(u,full=False):
  M=np.c_[design(u[:-1]),orbit(t,a,1/(freqs[k]+u[-1]/span),0,0)*w[:,None]]
  beta=np.linalg.lstsq(M,y*w,rcond=None)[0]
  return beta if full else y*w-M@beta
 lo,hi=opt.x*0+np.r_[-b,0,0,-.3,-.3],np.r_[b,.99,.99,.3,.3]
 sol=least_squares(r3,np.r_[opt.x,0],bounds=(np.r_[lo,-.35],np.r_[hi,.35]),max_nfev=320,ftol=1e-6,xtol=1e-6)
 amp=np.linalg.svd(r3(sol.x,True)[-4:].reshape(2,2),compute_uv=False)[0]
 dbic=n*np.log(opt.cost/sol.cost)-5*np.log(n)
 path=Path('res' if harm else 'noH');path.mkdir(exist_ok=True)
 np.savetxt(path/f'{sid}.csv',np.c_[t,a,p,y,1/w,opt.fun/w],delimiter=',',header='days_from_J2017.5,angle_rad,pf,y_mas,error_mas,K2_residual_mas',comments='')
 return dict(source_id=sid,n=n,strict=r.strict_sample,P1=P[0],P2=P[1],P3=P3,peak=peak,fap=(1+sum(power[:,1:B+1].max(0)>=peak))/(B+1),rms=np.std(opt.fun/w),converged=opt.success,plx_fit=np.linalg.lstsq(X,y*w,rcond=None)[0][2],plx=r.parallax,days=max(g)+1,white_fap=fp,min_delete=min(keep),jointP=1/(freqs[k]+sol.x[-1]/span),amp_mas=amp,deltaBIC=dbic,conv3=sol.success,B=B)
if __name__=='__main__':
 for f in sorted(glob.glob('fits/*.fits')):
  if Path('res/'+Path(f).name.split('_')[0]+'.result').exists():continue
  try:
   z=fit(f,int(sys.argv[1]));print(z,flush=True)
   pd.DataFrame([z]).to_csv('res/'+str(z['source_id'])+'.result',index=False)
  except Exception as ex:print(f,repr(ex),flush=True)
