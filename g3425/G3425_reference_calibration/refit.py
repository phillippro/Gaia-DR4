"""Run from original G3425_joint_fit.zip extracted directory. Pass refit directory as argv[1]."""
import pathlib,sys,numpy as np,pandas as pd
wd=pathlib.Path(sys.argv[1]);s=pathlib.Path('analysis.py').read_text().split("if __name__=='__main__'")[0]
s=s.replace('if light:p0+=','if both>0:p0+=[zp];lo+=[-.35];hi+=[.35]\n if light:p0+=').replace('(pi+zp)*pf','(pi+(p[21] if both>0 else zp))*pf').replace('if detail:return','if both>0:parts.append(np.array([(p[21]-zp)/both]))\n  if detail:return')
ctx={};exec(s,ctx)
d=pd.read_csv(wd/'cal.csv');j=d.floor.median()
rng=np.random.default_rng(391);jb=np.quantile(np.median(rng.choice(d.floor,(10000,len(d)),replace=True),axis=1),[.025,.975])
print('floor_CI',jb,flush=True)
z=d.tentative_parallax_bias.median()
try:
 import json
 a=json.loads((wd/'qsummary.json').read_text());zz=z+a['offset'];zs=a['se']
except FileNotFoundError:zz=z;zs=None
cases=[('raw',j,0.,0),('catalog',j,z,0)]
if zs:cases+= [('anchor_fixed',j,zz,0),('anchor',j,zz,zs),('anchor_p84',d.floor.quantile(.84),zz,zs),('anchor_floor_lo',jb[0],zz,zs),('anchor_floor_hi',jb[1],zz,zs),('weak_zp',j,zz,1.),('inner_2deg',j,z+.0430349509,.0735568675),('transfer_20uas',j,zz,np.hypot(zs,.02)),('transfer_50uas',j,zz,np.hypot(zs,.05))]
out=[]
for name,jj,zc,ze in cases:
 ctx['dy']=np.hypot(np.asarray(ctx['al'])[:,4],jj)
 f=ctx['run'](zc,True,False,ze);dark=ctx['run'](zc,False,False,ze,f.x)
 n=len(ctx['y'])+len(ctx['vr'])+8+int(ze>0)
 out.append(dict(case=name,floor=jj,z_cal=zc,z_err=ze,delta_bic=2*(dark.cost-f.cost)-np.log(n),bright_pi=f.x[7],dark_pi=dark.x[7],fluxratio=f.x[-1],zp_dark=dark.x[21] if ze>0 else zc,zp_bright=f.x[21] if ze>0 else zc))
pd.DataFrame(out).to_csv(wd/'fit.csv',index=False)
