from pathlib import Path
import numpy as np,pandas as pd,subprocess,itertools,shutil,re
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.ndimage import gaussian_filter1d
root=Path.cwd();out=root/'runs';out.mkdir(exist_ok=True)
spds=[0,10,50,100,150,200]; old=(881.,7.12,.04,1.63,23.3,17.5)
new=(879.3406,(1.6608-1.4216)*879.3406/(2*np.pi),.0549,1.6608,22.8321,.497*22.8321)
def rv(t,o):
 P,t0,e,om,k,b=o
 M=2*np.pi*(t-t0)/P;E=M.copy()
 for _ in range(5):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
 v=np.cos(np.arctan2(np.sqrt(1-e**2)*np.sin(E),np.cos(E)-e)+om)+e*np.cos(om)
 return np.column_stack([k*v,-b*v])
def runfd(w,y,sn,t,o,sb2,label,lf=.48/1.48):
 wd=out/label;wd.mkdir(exist_ok=True)
 # 0.48 is interpreted as F2/F1 for the light normalization.
 P,tp,e,om,k,b=o;cols='1 1 0' if sb2 else '1 0 0'
 inp=f"master {np.log10(w[0])-1e-8:.12f} {np.log10(w[-1])+1e-8:.12f} fit {cols}\n"
 for ti,si in zip(t,sn):inp+=f"{ti:.10f} 0 {1/si:.10f} "+(f"{1-lf} {lf}\n" if sb2 else "1\n")
 inp+="1 0 0 0 0 0 0 0 0 0 0 0\n"+f"{P} 0 {tp} 0 {e} 0 {om*180/np.pi} 0 {k} 0 {b} 0 0 0\n0 0 .00001\n"
 np.savetxt(wd/'master',np.column_stack([np.log10(w),y.T]),header=f'{len(t)+1} X {len(w)}',comments='# ',fmt='%.12g')
 (wd/'input.in').write_text(inp);v=subprocess.run([str(root/'fd3')],input=inp,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,cwd=wd,timeout=20);(wd/'stdout').write_text(v.stdout);v.check_returncode()
 rr=np.loadtxt(wd/'fit.res')[:,1:].T
 return np.loadtxt(wd/'fit.mod')[:,1:].T,rr
def shifts(v,n):
 pos=np.arange(n)-v/7;l=np.floor(pos).astype(int);z=pos-l
 return sparse.csr_matrix((np.r_[1-z,z],(np.tile(np.arange(n),2),np.r_[np.clip(l,0,n-1),np.clip(l+1,0,n-1)])),shape=(n,n))
def ss(y,wt,t,o,sel,sb2,lf=.48/1.48):
 n=y.shape[1];v=rv(t,o);ds=[]
 for a,b in v:
  A=shifts(a,n)
  if sb2:A=sparse.hstack([(1-lf)*A,lf*shifts(b,n)],format='csr')
  ds.append(A)
 A=sparse.vstack([ds[j] for j in sel]).tocsr();weights=wt[sel].ravel()/np.max(wt)
 W=A.multiply(weights[:,None]);D=sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n))
 L=sparse.kron(sparse.eye(2 if sb2 else 1),D)
 # d2 penalty on scales near/below the sampling per resolution element; fix continuum gauge with tiny ridge.
 Q=A.T@W+.016*(L.T@L)+1e-5*sparse.eye(A.shape[1]);sol=spsolve(Q.tocsc(),W.T@(y[sel]-1).ravel());res=y-1-np.array([d@sol for d in ds])
 return sol.reshape(-1,n)+1,res
def rms(r,wt):return np.sqrt(np.sum(r*r*wt)/wt.sum())
rows=[]
for arm in 'BR':
 for speed in spds:
  d=np.load(root/'input'/f'{arm}{speed}.npz');w,y,wt,t,sn=[d[k] for k in ['wave','y','weights','t','snr']];sel=np.arange(len(t))
  for tag,q in [('paper',.75),('joint',.497)]+[(str(q),q) for q in [.7,.8,1,1.2,1.4]]:
   o=new if tag=='joint' else (*old[:-1],old[-2]*q)
   if tag=='paper':o=old
   pre=f'{arm}{speed}_{tag}'
   s,r=ss(y,wt,t,o,sel,True);s1,r1=ss(y,wt,t,o,sel,False)
   # Held-out scores re-estimate both unknown stellar spectra on the other nights.
   cv=[]
   for j in sel:
    keep=sel[sel!=j]
    r0=ss(y,wt,t,o,keep,False)[1][j];r2=ss(y,wt,t,o,keep,True)[1][j]
    cv.append(np.sum(wt[j]*(r0*r0-r2*r2)))
   np.savez(out/(pre+'_ss.npz'),models=s,res=r,res1=r1,cv=cv)
   rows.append([arm,speed,tag,'SS',rms(r1,wt),rms(r,wt),sum(np.array(cv)>0),sum(cv)])
   if arm=='B' and tag in ['paper','joint']:
    b,z=runfd(w,y,sn,t,o,True,pre+'_sb2');a,z1=runfd(w,y,sn,t,o,False,pre+'_sb1')
    np.savez(out/(pre+'_fd.npz'),models=b,res=z,res1=z1)
    rows.append([arm,speed,tag,'FD3',rms(z1,wt),rms(z,wt),np.nan,np.nan])
pd.DataFrame(rows,columns=['arm','vsini','orbit','method','weighted_rms_sb1','weighted_rms_sb2','cv_nights_improved','cv_gain']).to_csv(root/'summary.csv',index=False)
