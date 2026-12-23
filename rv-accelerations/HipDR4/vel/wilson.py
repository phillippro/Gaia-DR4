"""Unordered velocity-pair (Wilson relation) profile for contamination flags, not a dynamical orbit."""
import pandas as pd,numpy as np
from pathlib import Path
def pairs(d):
 mask=d.rv_validity_flag_primary & d.rv_validity_flag_secondary & d.obs_time_rv.notna() & d.radial_velocity_primary.notna() & (d.radial_velocity_primary_error>0) & d.radial_velocity_secondary.notna() & (d.radial_velocity_secondary_error>0)
 return d[mask].copy()
def calc(h,floor=1.):
 v=h.radial_velocity_primary.to_numpy(float);u=h.radial_velocity_secondary.to_numpy(float)
 s1=h.radial_velocity_primary_error.to_numpy(float);s2=h.radial_velocity_secondary_error.to_numpy(float)
 # Only use resolved pairs with moderate uncertainties. Retain all data in double.parquet.
 keep=(np.abs(v-u)>10.)&(np.abs(v-u)<500)&(np.abs(v)<800)&(np.abs(u)<800)&(np.maximum(s1,s2)<10)
 r=dict(n_all=len(h),n=int(keep.sum()))
 if not keep.any():return r
 v=v[keep];u=u[keep];s=np.hypot(np.maximum(s1,s2)[keep],floor)
 z=h.obs_time_rv.to_numpy(float)[keep]
 days=np.sort(z)
 m=(v+u)/2;d=np.abs(v-u)
 def chi(v):return np.sum(((v-np.average(v,weights=s**(-2)))/s)**2)
 r.update(vis=int(1+sum(np.diff(days)>4)),span_d=np.ptp(z),med_sep=np.median(d),min_sep=np.min(d),max_sep=np.max(d),chi_const_lo=chi(np.minimum(v,u)),chi_const_hi=chi(np.maximum(v,u)))
 if len(m)<3:return r
 # A constant gamma=(v1+q*v2)/(1+q) can lie in either branch
 # m +/- 0.5*d*(1-q)/(1+q); at a trial gamma, nearest branch changes only at m.
 # Equalize the two component errors to the larger one (plus a floor), making
 # the branch-specific variance identical for either assignment.
 ii=np.argsort(m);m=m[ii];d=d[ii];s=s[ii]
 w=s**(-2)
 def cumul(x):return np.r_[0,np.cumsum(x)]
 qm=np.arange(10,101)/100.;q=qm[:,None]
 coeff=(1-q)/(2*(1+q))
 orient=lambda x:2*cumul(x)-np.sum(x)
 H0=w.sum()
 H1=(m@w)+coeff*orient(w*d)
 H2=(m**2@w)+2*coeff*orient(w*m*d)+coeff**2*(d**2@w)
 gamma=np.clip(H1/H0,np.r_[-np.inf,m],np.r_[m,np.inf])
 cs=(H2-2*gamma*H1+gamma**2*H0)*(1+q)**2/(1+q*q)
 j=np.argmin(cs,axis=1);profile=cs.min(axis=1);k=np.argmin(profile)
 r.update(q_grid=qm[k],gamma_pair=gamma[k,j[k]],chi2_pair=profile[k],chi2_pair_nu=profile[k]/(len(m)-2),dchi_equal=profile[-1]-profile[k],dchi_q80=profile[qm<=.8].min()-profile[k],dchi_q90=profile[qm<=.9].min()-profile[k],q_min9=qm[(profile-profile[k])<=9].min(),q_max9=qm[(profile-profile[k])<=9].max())
 return r
def main():
 d=pairs(pd.read_parquet('double.parquet'))
 rows=[]
 for sid,h in d.groupby('source_id'):
  r=calc(h)
  for floor in (.5,2.):
   v=calc(h,floor)
   for n in ('q_grid','dchi_q80','chi2_pair_nu'):r[n+('_lo' if floor<1 else '_hi')]=v.get(n,np.nan)
  rows.append(dict(source_id=sid,**r))
 a=pd.DataFrame(rows).set_index('source_id')
 a['sample']=(a.n>=8)&(a.vis>=5)&(a.span_d>180)
 a['variable_pair']=a['sample']&(a.chi_const_lo>4*(a.n-1))&(a.chi_const_hi>4*(a.n-1))
 def flags(suffix):
  return a.variable_pair&(a['q_grid'+suffix]>=.9)&(a['chi2_pair_nu'+suffix]<2.5)&(a['dchi_q80'+suffix]>16)
 a['twin_warn']=flags('')
 a['twin_stress']=a.twin_warn&flags('_lo')&flags('_hi')
 a.to_csv('wilson.csv')
 print(a[['sample','variable_pair','twin_warn','twin_stress']].sum())
 print('floor .5/1/2',flags('_lo').sum(),flags('').sum(),flags('_hi').sum())
 print(a[a['sample']].describe().T.round(3).to_string())
 print(a[a.twin_stress].sort_values('dchi_q80',ascending=False).head(4).round(3).to_string())
 p=pd.read_csv('../parent.csv',index_col='source_id').join(a)
 print(p.groupby(['rv_assumed_sb2','twin_warn'],dropna=False).size().to_string())
if __name__=='__main__':main()
