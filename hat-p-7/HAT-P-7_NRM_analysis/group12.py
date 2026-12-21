import pandas as pd,numpy as np
d=pd.read_csv('night12.csv').sort_values('ut')
d=d[d['filter'].str.contains('9hole',na=False)].copy()
d['group']=((d.ra.diff().abs()+d.dec.diff().abs())>.08).cumsum()
print(d.groupby('group').agg({'ut':['min','size'],'ra':'mean','dec':'mean','itime':'median','targname':'first'}).round(4))
d.to_csv('sets12.csv',index=False)
