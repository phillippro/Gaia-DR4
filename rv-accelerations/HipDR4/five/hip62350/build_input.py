"""Construct the two-mission design without opening RV tables or using a measured velocity."""
from pathlib import Path
import numpy as np
import pandas as pd
import json,os,sys
here=Path(__file__).resolve().parent
root=here.parent.parent
sys.path.insert(0,str(root))
os.chdir(root)
import joint as j
sid=3927604694336986368
u=pd.read_parquet('acc_full.parquet',columns=['source_id','pmra','pmdec','parallax']).set_index('source_id').loc[sid]
h=pd.read_parquet('hip/ref.parquet').set_index('source_id').loc[sid]
th,ph,rh,nh,yh,sh=pd.read_parquet('hip/scans.parquet',filters=[('source_id','=',sid)])[['t','pf','s','c','y','sig']].values.T
g,ra,de,_,_=j.gaia(j.read_al()[sid])
a,b=np.deg2rad([ra,de]);ah,bh=np.deg2rad([h.ra,h.dec]);da=ah-a
den=np.sin(bh)*np.sin(b)+np.cos(bh)*np.cos(b)*np.cos(da)
point=j.R*np.array([np.cos(bh)*np.sin(da),np.sin(bh)*np.cos(b)-np.cos(bh)*np.sin(b)*np.cos(da)])/den
s=np.cos(da)*rh-np.sin(bh)*np.sin(da)*nh
c=np.sin(b)*np.sin(da)*rh+(np.sin(bh)*np.sin(b)*np.cos(da)+np.cos(b)*np.cos(bh))*nh
U=np.array([[-np.cos(a)*np.sin(b),-np.sin(a)*np.sin(b),np.cos(b)],[np.sin(a),-np.cos(a),0]])
G=pd.read_csv('phot/hosts.csv',index_col='source_id').loc[sid].phot_g_mean_mag
F=json.load(open('frame.json'))['bright' if G<6 else ('faint' if G>8.5 else 'mid')]
pos=U@F['orientation_mas'];spin=U@F['spin_masyr']
yh=yh+point[0]*s+point[1]*c-(pos[0]+spin[0]*th)*s-(pos[1]+spin[1]*th)*c-ph*F['plx_offset']
ng=len(g);na=len(th)+ng
t,S,C,pf,Y,err,tmpl=np.vstack((g,np.c_[th-26.25,s,c,ph,yh,np.hypot(sh,.6),th*0])).T
# Prior on systemic RV centered at zero. Only approximate geometry enters this first-order basis.
persp=t*u.parallax/(j.au*j.R)*(t*(u.pmra*S+u.pmdec*C)+u.parallax*pf)
D=np.zeros((na+5,11));y=np.zeros(na+5);A=np.zeros((na+5,4))
D[:na,:6]=np.c_[S,C,pf,t*S,t*C,tmpl]/err[:,None]
D[ng:na,6:10]=np.c_[s,c,th*s,th*c]/err[ng:,None]
D[na:na+4,6:10]=np.diag([1.,1.,1/.22,1/.22])
D[:na,10]=-persp/err;D[-1,10]=1/50
A[:na]=np.c_[t,S/err,C/err,0*t];y[:na]=Y/err
def pack(D,A,y,filename):
 B=np.delete(D,2,axis=1)
 U,s,_=np.linalg.svd(B,full_matrices=False)
 Q=U[:,s>1e-8]
 def project(v):return v-Q@(Q.T@v)
 p=project(D[:,2]);yy=project(y);par=(yy@p)/(p@p)
 np.savez(here/filename,al=A,base=yy-par*p,Q=Q,pl0=p,par=par,ng=ng,na=na,sid=sid,D=D,y=y)
 print(filename,Q.shape,par,np.linalg.norm(yy-par*p)**2)
assert ng==69 and na==141
pack(D,A,y,'astrometry.npz')
pack(D[:-1,:-1],A[:-1],y[:-1],'fixedzero.npz')
