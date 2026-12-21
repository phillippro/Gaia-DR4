from geom import *
os.makedirs('cache',exist_ok=True)
os.makedirs('done',exist_ok=True)
def work():
 meta=files('h')+files('j')+files('h1')+files('j1')
 with ProcessPoolExecutor(2) as pool:list(pool.map(frame,meta))
 idx=files('a')+['multi.csv']
 left=set(os.path.basename(f) for f in idx)
 while left:
  gname=sorted(left)[0];s=[f for f in meta if not os.path.exists('done/'+gname+'_'+f.replace('/','-')) and os.path.exists('cache/'+f.replace('/','-'))]
  left.remove(gname)
  if not s:continue
  t=sorted([f for f in left if all(not os.path.exists('done/'+f+'_'+e.replace('/','-')) for e in s)])+[gname]
  fr=pd.concat([pd.read_pickle('cache/'+f.replace('/','-')).assign(key=f.replace('/','-')) for f in s],ignore_index=True)
  tree=cKDTree(xyz(fr.s_ra,fr.s_dec));print(len(t),len(s),len(fr),flush=True)
  for f in t:
   g=pd.read_csv('a/'+f if f!='multi.csv' else f).drop_duplicates('source_id')
   d=match(g,fr,tree,fr.rad.max())
   if len(d):
    for key,r in d.groupby('key'):r.drop(columns='key').to_csv('done/'+f+'_'+key,index=False)
    print(f,len(d),d.source_id.nunique(),flush=True)
   for e in s:open('done/'+f+'_'+e.replace('/','-'),'a').close()
   if not any(os.path.exists('cache/'+e.replace('/','-')) and not os.path.exists('done/'+f+'_'+e.replace('/','-')) for e in meta):left.discard(f)
  del tree,fr
if __name__=='__main__':work()
