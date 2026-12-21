from scan import *
from astropy.timeseries import LombScargle
def inspect(s):
 for id,x in s[s.source_id.isin(s.loc[s.hit,'source_id'])].groupby('source_id'):
  y=x[x.transit_acq_flags&4096==0]
  if y.hit.sum()<1:continue
  row=y.loc[y.z.idxmax()]
  print(row.WDJ_Name,len(y),y.hit.sum(),round(row.depth,3),round(row.z,2),round(row.bp_depth,3),round(row.rp_depth,3),round(row.excess/row.base,3),sum(y.z<-5),int(row.g_obs_time))
  if y.hit.sum()>=2:
   print(y.nlargest(6,'depth')[['g_obs_time','depth','z','bp_depth','rp_depth','transit_acq_flags']].round(4).to_string(index=False))
   ls=LombScargle(y.g_obs_time,y.g_flux)
   f,p=ls.autopower(minimum_frequency=.1,maximum_frequency=6,samples_per_peak=10)
   print(1/f[p.argmax()],p.max(),ls.false_alarm_probability(p.max(),minimum_frequency=.1,maximum_frequency=6))
if __name__=='__main__':inspect(pd.read_csv('scores.csv.gz',dtype={'source_id':str}))
