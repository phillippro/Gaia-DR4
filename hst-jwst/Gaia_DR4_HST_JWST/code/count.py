from geom import *
for k in ['h','h1','j','j1']:
 n=0;miss=0
 for f in files(k):
  key='cache/'+f.replace('/','-')
  if not os.path.exists(key):continue
  a=pd.read_pickle(key);n+=len(a)
  for u in files('a')+['multi.csv']:
   miss+=not os.path.exists('done/'+os.path.basename(u)+'_'+key[6:])
 print(k,n,miss)
