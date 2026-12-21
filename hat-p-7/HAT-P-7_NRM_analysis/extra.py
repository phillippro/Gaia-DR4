from download import fetch,cf,pd,os
d=pd.read_csv('sets12.csv').query('11<=group<=28')
d.to_csv('cal12.csv',index=False)
with cf.ThreadPoolExecutor(10) as ex:list(ex.map(fetch,d.itertuples()))
print('downloaded',sum(os.path.exists('data/'+f) for f in d.koaid))
