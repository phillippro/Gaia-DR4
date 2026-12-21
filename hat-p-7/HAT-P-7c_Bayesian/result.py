from summary import *
import pandas as pd
rows=[]
for name in ['old','pre','base','four','replace','floor','quad','wide','drop','noGaia','noTTV','base1','base2','base13','flatM','limit400','limit500','betaE','limit1000']:
 if name in ['base1','base2','base13']:a=np.load(name+'.npy').T
 elif name in ['flatM','limit400','limit500','betaE','limit1000']:a=load('base')
 else:a=load(name)
 assert not np.iscomplexobj(a) and np.isfinite(a).all()
 b,r=calc(a,cap=int(name[5:]) if name.startswith('limit') else 800,kind={'flatM':1,'betaE':3}.get(name,0))
 rows.append([name,*np.ravel(b),*r[:2]])
 print(name,np.round(b[0],1),np.round(b[1],1),np.round(r[:2],4))
 if name=='base':
  print(np.round(b,3))
  w=a[0]*((a[1]>2)&(a[1]<800));w/=w.sum()
  ix=np.random.default_rng(12).choice(len(w),size=30000,p=w)
  pd.DataFrame(a[1:-1,ix].T,columns='mass_MJ i_deg P_year e a_au msini_MJ M2017p5_rad omega_star_rad Omega_rad Mstar_solar'.split()).to_csv('posterior.csv',index=False,float_format='%.8g')
  for thresh in [50,75,80,100,200,500]:print(thresh,w[a[1]<thresh].sum())
pd.DataFrame(rows,columns=['case']+[f'{q}_{p}' for q in ['M_MJ','i_deg','P_yr','e','a_au','msini_MJ'] for p in ['025','16','50','84','975']]+['prob_M_lt80','prob_i_gt90']).to_csv('cases.csv',index=False)
