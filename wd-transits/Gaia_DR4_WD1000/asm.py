import pandas as pd, numpy as np
d=pd.read_csv('ast1655')
x=pd.read_csv('scores.csv.gz').query('source_id==1306197930941817984').merge(d,on='transit_id')
x['angle']=x.scan_pos_angle.map(lambda a:float(a[1:].split(',')[0]))
print(x.nlargest(10,'depth')[['g_obs_time','depth','angle','blended','multipeak','ac_rate']].round(4).to_string(index=False))
print(x[x.g_obs_time.between(2710,2815)][['g_obs_time','depth','angle','bp_depth','rp_depth']].sort_values('g_obs_time').round(4).to_string(index=False))
