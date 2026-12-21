import pandas as pd,numpy as np
d=pd.read_csv('nearby1655380.csv');x=pd.read_csv('scores.csv.gz');x=x[x.source_id==1306197930941817984].copy()
d['dep']=1-d.g_flux/d.groupby('source_id').g_flux.transform('median')
x['ref_n']=[sum((abs(d.g_obs_time-t)<120/86400)&d.dep.notna()) for t in x.g_obs_time]
x['ref_med']=[d.loc[abs(d.g_obs_time-t)<120/86400,'dep'].median() for t in x.g_obs_time]
x['diff']=x.depth-x.ref_med
x.sort_values('g_obs_time').to_csv('LP387.csv',index=False)
print(x.nlargest(7,'depth')[['g_obs_time','depth','ref_n','ref_med','diff']])
print(x.groupby(x.g_obs_time.between(2710,2900))['depth'].describe())
