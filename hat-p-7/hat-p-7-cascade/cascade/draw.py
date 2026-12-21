import numpy as np,pandas as pd
d=pd.read_csv('../joint/weighted.csv.gz');d=d[d['sample']!='KPF']
g=np.random.default_rng(914276)
a=d.sample(n=96,replace=True,weights='weight',random_state=g).copy()
for name in ['phi','Mb','Mc','MB','nodeB','wB']:a[name]=g.uniform(0,2*np.pi,len(a))
a['IB']=g.uniform(40,140,len(a));a['qc']=a.sma*(1-a.ecc)
a['tB']=8/(15*np.pi)*(730**3/(a.period*.15))*(1-.7**2)**1.5
a.to_csv('draws.csv',index_label='source')
print(a.iloc[:32][['qc','tB']].describe())
