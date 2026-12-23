import pandas as pd,json,numpy as np
from pathlib import Path
d=pd.read_csv('data/all.csv')
v=pd.read_csv('data/gaia_fov.csv.gz')
keys=['g_bjd_tdb','g_drop_ppt','g_sigma_ppt','bp_drop_ppt','rp_drop_ppt','visit','af_outlier','af_prefilter','keep_bp','keep_rp']
t={s:json.loads(a[keys].to_json(orient='values',double_precision=9)) for s,a in v[v.keep_g].groupby('gaia_dr4')}
d=d.sort_values(['start','kind','mission','score'],ascending=[False,True,False,False])
trials=pd.read_csv('data/duo_windows.csv')
if 'kepler_extra_windows' not in trials:trials['kepler_extra_windows']=None
trials['below_H24_min']|=trials['below_M26_min']
alias={s:json.loads(a[['n','trial_d','FoV_in','cycles_in','below_H24_min','kepler_extra_windows']].to_json(orient='values',double_precision=9)) for s,a in trials.groupby('signal')}
top=pd.read_csv('data/first_pass.csv').signal.tolist()
ds=[d.to_dict('records'),t,alias,top]
ds[0]=json.loads(d.to_json(orient='records',double_precision=9))
raw=json.dumps(ds,ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<','\\u003c')
Path('Gaia_Transit_Explorer_EN.html').write_text(Path('view_template_en.html').read_text().replace('/*PAYLOAD*/',raw))
