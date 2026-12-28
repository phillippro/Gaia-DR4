"""Separate the 6–7 field follow-up and compare mask/cut effects."""
from fields import *
def run():
 cat=read('results/shapes.tsv')
 samples=[]
 for label in ['earlier','new','focus']:
  a=read('results/'+label+'_orbits.tsv')
  a['cohort']=label
  samples.append(a[['source_id','C','equivalent','n_flip','cohort']])
 v=pd.concat(samples)
 a=cat.drop(columns='cohort').merge(v,how='left',validate='1:1',on='source_id')
 assert a.C.notna().sum()==len(v)
 a=a.merge(read('inputs/parallax_full.tsv.gz')[['source_id','abs_D']],validate='1:1')
 a=a.merge(read('inputs/parent_catalog.tsv.gz')[['source_id','significance']],validate='1:1')
 rows=[]
 def add(t,run,scope,band,p,sub):
  for code in ['S','C']:
   z=t[t[code].notna()]
   if not len(z):continue
   k=int((z[code]>0).sum());n=len(z)
   ci=binomtest(k,n).proportion_ci()
   rows.append(dict(run=run,scope=scope,band=band,window=p,subset=sub,mode=code,n=n,k=k,lower=ci.low,upper=ci.high,
    p=binomtest(k,n).pvalue,positive_p=binomtest(k,n,alternative='greater').pvalue,
    agree=(z.C*z.S>0).sum() if code=='C' else np.nan,
    med=z[code].median(),absc=z[code].abs().median(),abs_equiv=z.equivalent.abs().median() if code=='C' else np.nan))
 for run in ['main','supp']:
  c=a[a.run==run]
  if run=='main':c=c[c.G>=6]
  for scope,t in [('full',c),('broad',c[c.cohort.isin(['earlier','new'])]),('new',c[c.cohort=='new']),('focus',c[c.cohort=='focus'])]:
   for l,h in [(0,3.81),(4,5),(5,6),(6,7),(7,9),(9,12),(12,15),(15,18),(18,25),(6,25)]:
    g=interval(t,l,h)
    if not len(g):continue
    for name,z in [('central',g[g.center]),('adjacent',g[~g.center]),('inner',g[g.period.between(350,380,inclusive='left')]),('wings',g[g.center&~g.period.between(350,380,inclusive='left')])]:
     if not len(z):continue
     for sub,x in [('all',z),('D3',z[z.abs_D<=3]),('axis5',z[z.significance>=5])]:
      if scope=='full' and run=='main':
       x=x.copy();x['C']=np.nan
      add(x,run,scope,str(l)+'-'+str(h),name,sub)
 save(rows,'windows')
if __name__=='__main__':run()
