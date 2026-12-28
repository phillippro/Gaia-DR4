"""Check the consistency of archival Hipparcos and DR4 on the common tangent plane.
This is a frame check, not a sample cut or planet search. Frame parameters come
from phillippro/Gaia-DR4 at dfa87ea4d382a6dfe0c56d2bd5fdddfce44e1605,
rv-accelerations/HipDR4/frame.json. Use HGCA for perspective RV and stratification.
"""
import numpy as np,pandas as pd,json
from pathlib import Path
import argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--inputs',type=Path,default=Path('../snowline/rv_feasibility/inputs'))
parser.add_argument('--hip',type=Path,default=Path('.'))
parser.add_argument('--frame',type=Path,default=Path('../../rv-accelerations/HipDR4/frame.json'))
parser.add_argument('--output',type=Path,default=Path('frame_check.csv'))
options=parser.parse_args()
base=options.inputs
g=pd.concat([pd.read_csv(base/f,dtype={'source_id':'int64'})for f in ('dr4.csv','dr4more.csv')]).set_index('source_id')
h=pd.read_parquet(options.hip/'ref.parquet').set_index('source_id')
m=pd.read_csv(base/'motion.tsv',sep='\t').set_index('hip_id')
sc=pd.read_parquet(options.hip/'scans.parquet').groupby('source_id')
gg=pd.read_csv(base/'transits.tsv',sep='\t').groupby('source_id')
fr=json.loads(options.frame.read_text())
R=180*3600*1000/np.pi;au=4.740470464
data=[]
for sid,ref in h.iterrows():
    ga=g.loc[sid];hg=m.loc[ref.hip];tG=gg.get_group(sid)
    t,psi,pf,Y,sig=tG['t_ast_yr psi plx_factor ast_obs ast_err'.split()].to_numpy().T
    def fit(t,s,c,pf,Y,sig):
        A=np.column_stack((s,c,pf,s*t,c*t))
        return np.linalg.lstsq(A/sig[:,None],Y/sig,rcond=None)[0]
    s=np.sin(psi);c=np.cos(psi)
    pmx,pmy,plx=hg.pmra_hg,hg.pmdec_hg,hg.parallax_gaia
    rv=hg.radial_velocity if np.isfinite(hg.radial_velocity) else 0.
    def persp(t,s,c,pf):
        return t*rv*plx/(au*R)*(t*(pmx*s+pmy*c)+plx*pf)
    fg=fit(t,s,c,pf,Y+persp(t,s,c,pf),sig)
    a,b,ah,bh=np.deg2rad([ga.ra,ga.dec,ref.ra,ref.dec]);da=ah-a
    den=np.sin(bh)*np.sin(b)+np.cos(bh)*np.cos(b)*np.cos(da)
    target=R*np.array([np.cos(bh)*np.sin(da),np.sin(bh)*np.cos(b)-np.cos(bh)*np.sin(b)*np.cos(da)])/den
    th,ph,rh,nh,yh,sh=sc.get_group(sid)['t pf s c y sig'.split()].to_numpy().T
    s=np.cos(da)*rh-np.sin(bh)*np.sin(da)*nh
    c=np.sin(b)*np.sin(da)*rh+(np.sin(bh)*np.sin(b)*np.cos(da)+np.cos(b)*np.cos(bh))*nh
    U=np.array([[-np.cos(a)*np.sin(b),-np.sin(a)*np.sin(b),np.cos(b)],[np.sin(a),-np.cos(a),0]])
    G=ga.phot_g_mean_mag
    F=fr['bright' if G<6 else ('faint' if G>8.5 else 'mid')]
    pos=U@F['orientation_mas'];spin=U@F['spin_masyr']
    yy=yh+target[0]*s+target[1]*c+persp(th-26.25,s,c,ph)
    yy-=(pos[0]+spin[0]*th)*s+(pos[1]+spin[1]*th)*c+ph*F['plx_offset']
    fh=fit(th,s,c,ph,yy,sh)
    offset=fh[:2]-fg[:2]+26.25*fg[3:]
    offset_hg=fh[:2]-fg[:2]+26.25*np.array([pmx,pmy])
    data.append([ref['name'],ref.hip, sid, hg.chisq, np.isfinite(ga.pmra),*fg[:2],*offset,*offset_hg,fh[2]-fg[2],*(fh[3:]-fg[3:]),np.linalg.norm(offset), np.linalg.norm(offset_hg)])
res=pd.DataFrame(data,columns='name hip source_id chi pm_present gx gy dx dy dx_hg dy_hg dplx dpmx dpmy dpos dpos_hg'.split())
res.to_csv(options.output,index=False)
print(res[res.chi<10].describe(percentiles=[0.5,.95,.99]).T.round(4).to_string())
print(res.nlargest(15,'dpos_hg').round(3).to_string(index=False))
