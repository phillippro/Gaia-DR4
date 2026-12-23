"""Test a shared physical amplitude at the catalogue parallax for supplemental cases."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import joint as j,profiles,assess, wild
import pandas as pd, numpy as np
def run():
 profiles.init()
 z=pd.read_csv('spectra/rvtest.csv').set_index('source_id')
 v=j.split(pd.read_csv('spectra/nightly.csv'),['t','rv','err','ic'])
 al=j.read_al()
 rows=[]
 sel=z[(z.extra_pass & z.Mdark.lt(80)) | (z.hip.isin([79619,3850]))]
 for i,b in sel.iterrows():
  u=j.stars[i];vs=(u['pmra']**2+u['pmdec']**2)*j.au/(j.R*u['parallax'])
  t,r,err,ic=v[i].T
  j.rad[i]=np.vstack((j.rad[i],np.c_[t,r+vs*t,np.hypot(.005,err),ic,np.ones(len(v[i]))]))
  a=j.solve(i,al[i],dense=True,dark=True,limits=True,initial=j.topars(b))
  pr=profiles.run((a,al[i],True))
  a['gap_profile']=pr.gap_profile.iloc[0];a['alt_profile']=pr.alt_profile.iloc[0]
  a['delta_chi_raw']=a['chi']-b.chi
  rows.append(a)
 q=pd.DataFrame(rows);q.to_csv('spectra/darktest.csv',index=False)
 print(q['hip P e inc eP Mdark K Mlow Mhigh chiR gap_profile delta_chi_raw'.split()].round(2).to_string(index=False))
if __name__=='__main__':run()
