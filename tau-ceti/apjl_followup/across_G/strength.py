"""Exploratory decomposition after the focused formal-error sensitivity test."""
from fields import *
def main():
 d=read('inputs/parent_catalog.tsv.gz')
 a=pd.concat([read('results/'+k+'_orbits.tsv').assign(label=k) for k in ['earlier','new','focus']])
 t=d.merge(a[['source_id','C','label','equivalent']],how='left',validate='1:1',on='source_id')
 t=t[(t.run=='main')&(t.G>=6)].copy()
 t['band']=np.minimum(18,3*(t.G//3)).astype(int)
 t['inner']=(t.period>=350)&(t.period<380)
 t['weak']=t.semi_major_axis<5*t.semi_major_axis_error
 assert (t.weak==(t.significance<5)).all()
 t['zone']=np.select([t.inner,t.center],['inner','wings'],default='adjacent')
 t['setname']=np.select([t.label=='focus',t.label.notna()],['focus','broad'],default='outside')
 save(t[['source_id','G','period','zone','setname','band','significance','weak','S','C','equivalent','flags']],'strength_stars')
 rows=[]
 for scope,z in [('focus',t[t.setname=='focus']),('broad',t[t.setname=='broad']),('outside',t[t.setname=='outside']),('all',t),('otherG',t[t.band!=9])]:
  for band,u in [('all',z)]+list(z.groupby('band')):
   for win,w in list(u.groupby('zone'))+[('central',u[u.center])]:
    for mode in (['S'] if scope in ['outside','all'] else ['C','S']):
     v=w[w[mode].notna()]
     if not len(v):continue
     row=dict(scope=scope,band=band,zone=win,mode=mode)
     counts=[]
     for key,sub in [('low',v[v.weak]),('high',v[~v.weak])]:
      n=len(sub);k=sum(sub[mode]>0)
      counts.append([k,n-k])
      row.update({key+'_n':n,key+'_pos':k,key+'_abs':sub[mode].abs().median(),key+'_med':sub[mode].median(),
       key+'_abs_b':sub.equivalent.abs().median() if mode=='C' else np.nan,
       key+'_flag0':sum(sub['flags']==0),key+'_period':sub.period.median(),key+'_ecc':sub.eccentricity.median()})
     row['fisher']=fisher_exact(counts)[1]
     rows.append(row)
 save(rows,'strength')
if __name__=='__main__':main()
