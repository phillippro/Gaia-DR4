from summary import *
import pandas as pd
rows=[]
for n in ['base','joint','red','broad','tight','omit','pair','joint31','joint32','joint33']:
 a=load(n) if not n[-1].isdigit() else np.load(n+'.npy').T
 b,r=calc(a);print(n,np.round(b[:3],1).tolist(),np.round(r[:2],3))
 rows.append([n,*np.ravel(b),*r[:2]])
 if n=='joint':
  print('e,a,msini',np.round(b[3:],3))
  w=a[0]*((a[1]>2)&(a[1]<800));w/=w.sum()
  ix=np.random.default_rng(17).choice(len(w),size=30000,p=w)
  pd.DataFrame(a[1:-1,ix].T,columns='mass_MJ i_deg P_year e a_au msini_MJ M2017p5_rad omega_star_rad Omega_rad Mstar_solar'.split()).to_csv('KPF_posterior.csv',index=False,float_format='%.8g')
pd.DataFrame(rows,columns=['case']+[f'{q}_{p}' for q in ['M_MJ','i_deg','P_yr','e','a_au','msini_MJ'] for p in ['025','16','50','84','975']]+['prob_M_lt80','prob_i_gt90']).to_csv('KPF_cases.csv',index=False)
