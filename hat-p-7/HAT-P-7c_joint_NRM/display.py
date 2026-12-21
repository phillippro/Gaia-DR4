import pandas as pd
d=pd.read_csv('evidence.csv');q=pd.read_csv('stats.csv')
print(d.query("sample=='RV' or model=='physical'")[['sample','model','logZphoto_dark','lnZ0_NRM','lnBF','BF','ESS','p80','pgt90','pold']].round(4).to_string(index=False))
print(q.query("sample in ['RV','KPF'] and (field in ['mass','inc'] or (sample=='RV' and model=='physical'))").round(5).to_string(index=False))
