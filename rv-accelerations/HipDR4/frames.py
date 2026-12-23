"""Solve differential Hip2 to DR4 frame on independent calibration objects. Distances in mas, motions in mas/yr."""
import pandas as pd, numpy as np,json
from pathlib import Path
from scipy.spatial import cKDTree
R=206264806.247
def basis(ra,dec):
 a=np.radians(ra);d=np.radians(dec);s=np.sin(a);c=np.cos(a);u=np.sin(d);v=np.cos(d)
 return np.c_[v*c,v*s,u],np.c_[-s,c,0*s],np.c_[-c*u,-s*u,v]
def solve(U,y,err):
 A=U.reshape(-1,3);Y=y.ravel();w=1/err.ravel()**2
 z=np.zeros(3)
 for _ in range(18):
  q=np.sqrt(np.sum(((y-(A@z).reshape(y.shape))/err)**2,axis=1))
  ww=(1/(1+(q/3)**2)).repeat(2)*w
  z=np.linalg.solve((A.T*ww)@A,(A.T*ww)@Y)
 r=y-(A@z).reshape(y.shape)
 return z, r
def main():
 g=pd.concat([pd.read_csv(f) for f in sorted(Path('cal').glob('c*.csv'))],ignore_index=True).dropna(subset=['pmra','pmdec']).drop_duplicates('source_id')
 h=pd.read_csv('hip/hip2java.csv')
 p=pd.read_csv('parent.csv')
 h=h[(h.sn==5)&(h.f2<2)&~h.hip.isin(p.hip)&(h.e_pm_ra<2.5)&(h.e_pm_de<2.5)].reset_index(drop=True)
 g=g[~g.source_id.isin(p.source_id)].reset_index(drop=True)
 r,e,n=basis(g.ra,g.dec);b,be,bn=basis(h.ra,h.dec)
 mu=g.pmra.to_numpy()[:,None]*e+g.pmdec.to_numpy()[:,None]*n
 v=(g.radial_velocity.fillna(0)*g.parallax/4.74047).to_numpy()[:,None]*r+mu
 dt=-26.25
 x=r+dt*v/R
 norm=np.linalg.norm(x,axis=1)[:,None]
 x/=norm
 d,i=cKDTree(x).query(b,k=2)
 mask=(d[:,0]*R<600)&(d[:,1]*R>1600)
 j=i[mask,0];h=h[mask].reset_index(drop=True);w=g.iloc[j].reset_index(drop=True)
 e,n,r=be[mask],bn[mask],b[mask];v=v[j];x=x[j]
 xx=-(e*x).sum(axis=1)*R;yy=-(n*x).sum(axis=1)*R
 ux=h.pm_ra-(e*v).sum(axis=1)/norm[j,0];uy=h.pm_de-(n*v).sum(axis=1)/norm[j,0]
 plx=h.plx-w.parallax/norm[j,0]
 sigp=np.c_[np.hypot(h.e_ra_rad,26.25*w.pmra_error),np.hypot(h.e_de_rad,26.25*w.pmdec_error)]
 sigv=np.c_[h.e_pm_ra,h.e_pm_de]
 ok=(abs(plx)<4*np.hypot(h.e_plx,.15))&(np.hypot(ux,uy)<6)&(np.hypot(xx,yy)<60)
 U=np.stack([n,-e],axis=1);y1=np.c_[xx,yy];y2=np.c_[ux,uy]
 out=pd.DataFrame(dict(source_id=w.source_id,hip=h.hip,ra=h.ra,dec=h.dec,G=w.phot_g_mean_mag,dra=xx,ddec=yy,dmra=ux,dmde=uy,dplx=plx,sdra=sigp[:,0],sddec=sigp[:,1],sdmra=sigv[:,0],sdmde=sigv[:,1],ok=ok))
 out.to_parquet('controls.parquet',index=False)
 obj={}
 cell=(h.ra//45).astype(int)+8*(np.floor(3*(np.sin(np.deg2rad(h.dec))+1)).astype(int))
 for name,sel in [('all',ok),('bright',ok&(out.G<6)),('mid',ok&out.G.between(6,8.5)),('faint',ok&(out.G>8.5))]:
  vals={'n':int(sel.sum())}
  for key,y,sig,floor in [('orientation_mas',y1,sigp,1.0),('spin_masyr',y2,sigv,.4)]:
   a=U[sel];b0=y[sel];w0=np.hypot(sig[sel],floor)
   z,res=solve(a,b0,w0)
   sub=cell[sel].to_numpy();reps=[]
   for ix in np.unique(sub):
    keep=sub!=ix
    reps.append(solve(a[keep],b0[keep],w0[keep])[0])
   vals[key]=z.tolist();vals[key+'_err']=(np.std(reps,axis=0)*np.sqrt(len(reps)-1)).tolist()
   vals[key+'_scatter']=(1.4826*np.median(abs(res),axis=0)).tolist()
  vals['plx_offset']=float(np.median(plx[sel]))
  print(name,vals,flush=True);obj[name]=vals
 Path('frame.json').write_text(json.dumps(obj,indent=2))
if __name__=='__main__':main()
