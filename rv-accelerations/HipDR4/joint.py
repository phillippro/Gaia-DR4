"""All angles in radians internally. t is Julian yr from J2017.5. Positive RV is receding."""
import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np,pandas as pd
import json,glob,time,traceback,multiprocessing as mp
from pathlib import Path
import corbit
R=206264806.247;au=4.74047046;pi=np.pi
def grid(dense=1):
 P=np.unique(np.r_[1/np.linspace(1/82,1/4,52*dense),2.7,3.2,3.6,np.geomspace(10,78,13*dense)])
 return np.array([[np.log(p),e,m] for p in P for e,n in [(.01,1),(.42,5*dense),(.72,7*dense),(.9,4*dense)] for m in np.arange(n)*2*pi/n])
GRID=grid(1);DENSE=grid(2)
def split(df,cols):
 a=df[cols].to_numpy(float);return {i:a[v] for i,v in df.groupby('source_id',sort=False).indices.items()}
def load():
 global refs,hip,rad,fr,stars
 hh=pd.read_parquet('hip/ref.parquet').set_index('source_id')
 d=pd.read_parquet('acc_full.parquet').set_index('source_id')
 p=pd.read_csv('phot/hosts.csv',index_col=0)
 refs=hh.T.to_dict('dict')
 hip=split(pd.read_parquet('hip/scans.parquet'),['t','pf','s','c','y','sig'])
 v=pd.read_parquet('vel/rv.parquet')
 v['ic']=pd.Categorical(v.inst,categories=['G','MRS','LRS','AP1','APN','APS']).codes
 rad=split(v,['t','rv','err','ic','robust'])
 fr=json.load(open('frame.json'))
 stars=d.join(p[['M1','M1_lo','M1_hi','phot_g_mean_mag','clean_host','no_orbit']]).T.to_dict('dict')
def read_al(files=None):
 files=files if files is not None else sorted(glob.glob('al/*.parquet'))
 x=pd.concat([pd.read_parquet(f) for f in files],ignore_index=True).drop_duplicates(['source_id','transit_id'])
 return split(x,['t','psi','pf','y','sig','tmpl','ra0','dec0'])
def gaia(d):
 t,psi,pf,y,err,tmp,ra,de=d.T
 s,c=np.sin(psi),np.cos(psi)
 A=np.c_[s,c,pf,t*s,t*c,s*t*t,c*t*t,s*t**3,c*t**3,tmp]
 z=np.ones(len(s),bool)
 for k in range(3):
  b=np.linalg.lstsq(A[z]/err[z,None],y[z]/err[z],rcond=None)[0]
  r=(y-A@b)/err
  z=abs(r)<max(7,7*np.median(abs(r[z]))*1.4826)
 if z.sum()<14:raise ValueError('few clean transits')
 return np.c_[t,s,c,pf,y,err,tmp][z],ra[0],de[0],None,int((~z).sum())
# Independent catalog-space consistency test. The 28 quadrature entries are integration nodes,
# never data. Only 9 nonzero, covariance-whitened constraints enter the objective.
x,w=np.polynomial.legendre.leggauss(14);t0=2.62*x-.225
pol=np.c_[1+0*x,t0,(t0*t0-2.25)/2,t0*(t0*t0-4)/6]
op=np.linalg.solve((pol.T*w)@pol,pol.T*w)
proj=np.zeros((9,28));proj[[0,3,5,7],:14]=op;proj[[1,4,6,8],14:]=op
keys='ra dec parallax pmra pmdec acceleration_ra acceleration_dec derivative_acceleration_ra derivative_acceleration_dec'.split()
def catalog(u):
 if u['solution_type']!='JerkColour':raise ValueError('VIM')
 rho=np.eye(10);rho[np.tril_indices(10,-1)]=np.fromstring(u['correlations'][1:-1],sep=',')
 rho=np.delete(np.delete(rho+rho.T-np.eye(10),5,axis=1),5,axis=0)
 se=np.array([u[k+'_error'] for k in keys])
 L=np.linalg.inv(np.linalg.cholesky(rho*se[:,None]*se))
 values=np.array([0,0]+[u[k] for k in keys[2:]])
 s=np.arange(28)<14
 return np.c_[np.tile(t0,2),s,~s,np.zeros((28,2)),np.ones(28),np.zeros(28)],u['ra'],u['dec'],(L,values),0
def setup(i,d=None,frame=1,persp=True,floor=1.,jitter=.6,drop=0,rvfilter=True,drift=.22,gscale=1,rvscale=1,dark=False,skiprv=0):
 u=stars[i];h=refs[i]
 g,ra,de,comp,nclip=gaia(d) if d is not None else catalog(u)
 a,b=np.deg2rad([ra,de]);ah,bh=np.deg2rad([h['ra'],h['dec']]);da=ah-a
 den=np.sin(bh)*np.sin(b)+np.cos(bh)*np.cos(b)*np.cos(da)
 point=R*np.array([np.cos(bh)*np.sin(da),np.sin(bh)*np.cos(b)-np.cos(bh)*np.sin(b)*np.cos(da)])/den
 th,ph,rh,nh,yh,sh=hip[i].T
 s=np.cos(da)*rh-np.sin(bh)*np.sin(da)*nh
 c=np.sin(b)*np.sin(da)*rh+(np.sin(bh)*np.sin(b)*np.cos(da)+np.cos(b)*np.cos(bh))*nh
 U=np.array([[-np.cos(a)*np.sin(b),-np.sin(a)*np.sin(b),np.cos(b)],[np.sin(a),-np.cos(a),0]])
 G=u['phot_g_mean_mag']; key='bright' if G<6 else ('faint' if G>8.5 else 'mid')
 F=fr[key if frame!=2 else 'all']
 pos=U@F['orientation_mas'];spin=U@F['spin_masyr']
 yh=yh+point[0]*s+point[1]*c
 if frame:yh=yh-(pos[0]+spin[0]*th)*s-(pos[1]+spin[1]*th)*c-ph*F['plx_offset']
 rr=rad[i];rvok=rr[:,4]==1
 vr=rr[rvok] if rvfilter and rvok.any() else rr
 if skiprv and len(vr)>7:
  vr=vr[np.argsort(vr[:,0])]
  k=max(1,int(len(vr)*.15));vr=vr[k:] if skiprv==1 else vr[:-k]
 tr,v,sr,inst,rob=vr.T
 gamma=np.median(v[inst==0]) if (inst==0).any() else np.median(v)
 st=vr[:,3].astype(int);l,ic=np.unique(st,return_inverse=True);ni=len(l)
 if drop:
  if drop==1:g=g[g[:,0]>np.quantile(g[:,0],.12)]
  if drop==2:g=g[g[:,0]<np.quantile(g[:,0],.88)]
 ng=len(g);nh=len(th);nr=len(tr);na=ng+nh
 t,S,C,pf,Y,err,tmpl=np.vstack((g,np.c_[th-26.25,s,c,ph,yh,np.hypot(sh,jitter),th*0])).T
 v=v.copy()
 err[:ng]*=gscale
 mu2=u['pmra']**2+u['pmdec']**2
 pl=u['parallax']
 dy=t*gamma*pl/(au*R)*(t*(u['pmra']*S+u['pmdec']*C)+pl*pf)
 vs=mu2*au/(R*pl)
 if persp:Y+=dy;v-=tr*vs
 n=na+nr+4
 D=np.zeros((n,10+ni));y=np.zeros(n);A=np.zeros((n,4))
 D[:na,:6]=np.c_[S,C,pf,t*S,t*C,tmpl]/err[:,None]
 D[ng:na,6:10]=np.c_[s,c,th*s,th*c]/err[ng:,None]
 D[-4:,6:10]=np.diag([1/floor]*2+[1/drift]*2)
 A[:na]=np.c_[t,S/err,C/err,0*t];y[:na]=Y/err
 ir=na+np.arange(nr);sr=sr*rvscale
 A[ir,0]=tr;A[ir,3]=1/sr
 D[ir,10+ic]=1/sr;y[ir]=v/sr
 W=None
 if comp is not None:
  L,z=comp;W=L@proj
  cc=0 if not np.isfinite(u['rv_used_in_astrometry']) else u['rv_used_in_astrometry']
  y[:ng]=0;D[:ng]=0;D[:9,:5]=L[:,:5]
  y[:9]=L@z+W@(dy[:ng] if persp else np.zeros(ng))-W@(t[:ng]**2*cc*pl/(au*R)*(u['pmra']*S[:ng]+u['pmdec']*C[:ng]))
 U0,s0,V=np.linalg.svd(D,full_matrices=False)
 ix=s0>1.e-10*s0[0];Q=U0[:,ix];inv=(V[ix].T/s0[ix])@Q.T
 if dark:
  import cdark
  f=cdark.Fit(A,Q,y,pl)
 else:f=corbit.Fit(A,Q,y)
 if W is not None:f.compress(W)
 r=y-Q@(Q.T@y)
 rt=tr/sr;rt-=Q[ir]@(Q[ir].T@rt)
 extra=dict(hip=int(h['hip']),ng=ng if comp is None else 0,nh=nh,nr=nr,nd=nr-ni,ninst=ni,rv_ok=bool(rvok.any()),nclip=nclip,iad_strict=bool(h['iad_strict']),gamma=gamma,persp_mas=np.hypot(u['pmra'],u['pmdec'])*gamma*pl/(au*R)*26.25**2,dvdt=vs,span=np.ptp(tr),sigma_rv=np.median(sr),theta_frame=np.linalg.norm(pos),spin=np.linalg.norm(spin))
 return f,A,y,inv,r,ng,na,ir,rt,W,extra
def seeds(f,dense=False):
 z=f.grid(DENSE if dense else GRID)
 out=[]
 def add(score,n,tol):
  lp=[]
  for j in np.argsort(-score):
   if all(abs(p-z[j,0])>tol for p in lp):
    out.append(z[j,:8]);lp.append(z[j,0])
    if len(lp)>=n:break
 scale=2 if dense else 1
 add(z[:,8]+z[:,10],9*scale,.061/scale)
 add(z[:,8]+z[:,9],4*scale,.12/scale)
 add(z[:,8],3*scale,.2/scale)
 if dense:
  add(z[:,9],6,.11)
  add(z[:,8]+z[:,10],6,.001)
 return np.unique(np.array(out),axis=0)
def orb(p,A,W):
 t,s,c,rv=A.T
 lp,e,m,la,inc,om,w,K=p
 M=(m+2*pi*t/np.exp(lp)+pi)%(2*pi)-pi
 E=M+np.copysign(.85*e,M)
 for j in range(12):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 X=np.cos(E)-e;Y=np.sqrt(1-e*e)*np.sin(E)
 x=X*np.cos(w)-Y*np.sin(w);z=X*np.sin(w)+Y*np.cos(w)
 val=np.exp(la)*(x*(c*np.cos(om)+s*np.sin(om))+z*np.cos(inc)*(s*np.cos(om)-c*np.sin(om)))+rv*K*(x/(1-e*np.cos(E))+e*np.cos(w))
 if W is not None:val[:9]=W@val[:28];val[9:28]=0
 return val
def mass(f,m):
 if not np.isfinite(f+m) or f<=0 or m<=0:return np.nan
 x=(m*m*f)**(1/3)+f
 for _ in range(7):x-=((x/(m+x))**2*x-f)/((x/(m+x))**2*(3-2*x/(m+x)))
 return x*1047.3486
def solve(i,d=None,dense=False,initial=None,only=False,limits=False,**kw):
 f,A,y,inv,r,ng,na,ir,rt,W,x=setup(i,d,**kw)
 g=[] if only else seeds(f,dense)
 if initial is not None:g=np.vstack((np.array(g).reshape(-1,8),np.atleast_2d(initial)))
 dark=kw.get('dark',False)
 if dark:
  g2=g.copy();g2[:,5:7]+=pi;g=np.vstack([g,g2])
 fit=f.opt(g,np.log(1.8),np.log(100),85 if dense else 45)
 fit=fit[np.argsort(fit[:,8])]
 b=fit[0];p=b[:8];p=f.opt(p[None,:],np.log(1.8),np.log(100),130)[0,:8]
 lp,e,m,la,inc,om,w,K=p
 P,a0=np.exp(lp),np.exp(la)
 Y=y-orb(p,A,W);coef=inv@Y
 plx=coef[2]
 J=f.deriv(p);res=J[:,0];chi=res@res;u=stars[i]
 alts=fit[abs(fit[:,0]-lp)>np.log(1.2)]
 if limits:
  for lo,hi in [(np.log(1.8),lp-np.log(1.2)),(lp+np.log(1.2),np.log(100))]:
   if lo>=hi:continue
   zz=f.opt(np.vstack([p,fit[:6,:8]]),lo,hi,70)
   alts=np.vstack((alts,zz))
 if len(alts):alt=alts[np.argmin(alts[:,8])];gap=alt[8]-chi;altp=np.exp(alt[0])
 else:gap=altp=np.nan
 nch=ng if W is None else 9
 cg=res[:ng]@res[:ng];ch=res[ng:na]@res[ng:na];cr=res[ir]@res[ir]
 scg=max(1,cg/max(1,nch-10));sch=max(1,ch/max(1,na-ng-4));scr=max(1,cr/max(1,x['nd']-3))
 T=J[:,1:].copy();T[:ng]/=np.sqrt(scg);T[ng:na]/=np.sqrt(sch);T[ir]/=np.sqrt(scr)
 if dark:T=T[:,:7]
 _,s0,Vt=np.linalg.svd(T,full_matrices=False)
 cov=(Vt.T/np.maximum(s0,1.e-9)**2)@Vt
 if dark:
  opk=np.vstack([np.eye(7),K*np.array([-1,e/(1-e*e),0,1,1/max(1.e-12,abs(np.sin(inc)))*np.cos(inc),0,0])])
  cov=opk@cov@opk.T
 er=np.sqrt(np.diag(cov))
 dga=(r[:na]@r[:na]+r[-4:]@r[-4:]-cg-ch-res[-4:]@res[-4:])/max(scg,sch)
 drv=(r[ir]@r[ir]-cr)/scr;drvt=drv-(rt@r[ir])**2/max(1.e-16,rt@rt)/scr
 Kp=2*pi*au*a0*np.sin(inc)/(P*plx*np.sqrt(1-e*e))
 u0=np.array([-1,e/(1-e*e),0,1,1/max(1.e-12,abs(np.sin(inc)))*np.cos(inc),0,0,0])
 jk=-Kp*u0;jk[-1]=1
 sk=np.sqrt(max(jk@cov@jk,0)+(.05*Kp)**2)
 Z=(K-Kp)/max(1.e-10,sk)
 fd=(a0/plx)**3/P**2
 frv=P*(K*np.sqrt(1-e*e)/(2*pi*au*max(1.e-7,np.sin(inc))))**3
 u1=np.array([-2.,0,0,3.,0,0,0,0]);m1=u['M1'];md=mass(fd,m1)
 se=np.sqrt(abs(u1@cov@u1))
 gl=np.array([0.,0,1,0,0,0,1,0])
 x.update(source_id=int(i),P=P,e=e,inc=np.degrees(inc),node=np.degrees(om),omega=np.degrees(w),M0=np.degrees(m),Tperi=2017.5-m*P/(2*pi),a0=a0,K=K,plx=plx,pmra=coef[3],pmdec=coef[4],dx=coef[0],dy=coef[1],template=coef[5],eP=P*er[0],ee=er[1],eM0=np.degrees(er[2]),ea0=a0*er[3],einc=np.degrees(er[4]),enode=np.degrees(er[5]),eomega=np.degrees(er[6]),eK=er[7],elong=np.degrees(np.sqrt(abs(gl@cov@gl))),chi=chi,chiG=cg/max(1,nch-10),chiH=ch/max(1,na-ng-4),chiR=cr/max(1,x['nd']-3),dast=dga,drv=drv,drvt=drvt,gap=gap/max(scg,sch,scr),Palt=altp,nseed=len(fit),Kdark=Kp,zK=Z,Mdark=md,Mlow=mass(fd*np.exp(-min(se,10)),u['M1_lo']),Mhigh=mass(fd*np.exp(min(se,10)),u['M1_hi']),Mrv=mass(frv,m1),M1=m1,maxRV=np.max(abs(res[ir])),maxAL=np.max(abs(res[:ng])),maxHip=np.max(abs(res[ng:na]),initial=0.),cond=s0[0]/max(1.e-14,s0[-1]))
 return x
def topars(b):
 return np.array([np.log(b.P),b.e,np.deg2rad(b.M0),np.log(b.a0),np.deg2rad(b.inc),np.deg2rad(b.node),np.deg2rad(b.omega),b.K])
def work(pair):
 i,d=pair
 try:return solve(i,d,limits=True)
 except Exception as e:
  print('FAILED',i,repr(e),flush=True);traceback.print_exc();return dict(source_id=int(i),error=repr(e))
def batch(mode,N=0,nproc=6):
 load()
 Path('fits').mkdir(exist_ok=True)
 start=time.time()
 with mp.get_context('fork').Pool(nproc) as pool:
  for _ in range(500 if mode=='watch' else 1):
   paths=sorted(glob.glob('al/*.parquet')) if mode!='cat' else ['cat']
   for file in paths:
    key=Path(file).stem
    dst=Path('fits')/(key+'.parquet')
    if not N and dst.exists():continue
    data=read_al([file]) if file!='cat' else dict.fromkeys(stars)
    pairs=list(data.items())[:N or None];results=[]
    for it,b in enumerate(pool.imap_unordered(work,pairs,chunksize=5)):
     results.append(b)
     if it%1000==999:print(key,it+1,round(time.time()-start,1),flush=True)
    a=pd.DataFrame(results).sort_values('source_id')
    if N:
     print(a[['hip','ng','P','e','a0','K','Kdark','eP','eK','chiG','chiH','chiR','drv','gap','Mdark']].round(3).head(10).to_string(index=False),round(time.time()-start,2));return
    a.to_parquet(dst.with_suffix('.tmp'),index=False);os.replace(dst.with_suffix('.tmp'),dst)
    print(key,len(a),round(time.time()-start,2),time.ctime(),flush=True)
   if mode=='watch':time.sleep(4)
if __name__=='__main__':batch(sys.argv[1],*[int(z) for z in sys.argv[2:]])
