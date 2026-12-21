from download import *
d=pd.read_csv('nrm.csv');d=d[d['filter'].str.contains('9hole',na=False)&(d.object!='KOI-0002')];d['dist']=abs(d.koaid.str.split('.').str[2].astype(int)-41700);names=d.groupby('object').dist.mean().sort_values().index[:14];print(names,flush=True)
d=d[d.object.isin(names)];d.to_csv('cal.csv',index=False)
with cf.ThreadPoolExecutor(10) as ex:list(ex.map(fetch,d.itertuples()))
