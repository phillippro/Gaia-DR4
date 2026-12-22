import pandas as pd,numpy as np
from pathlib import Path
d=pd.read_parquet('OpenOrbit_DR4_NSS/candidates.parquet')
g=pd.read_csv('Gaia_GOLD_snowline_data.csv').set_index('source_id')
assert d.index.is_unique and g.index.is_unique
print('GOLD overlap',len(g.index.intersection(d.index)))
d=d[(d.d<=500)&d.M1.between(.6,1.4)].copy()
for k in 'on':
 d[k]=d[k+'_ok']&d[k+'m'].between(5,20,inclusive='left')
print('O,N,both,agree,new',d.o.sum(),d.n.sum(),(d.o&d.n).sum(),(d.o&d.n&d.sagree).sum(),(d.o&~d.hasn).sum())
rng=np.random.default_rng(1222)
rows=[]
for k in 'on':
 for name,cut in [('base',d[k]),('clean',d[k]&d.clean),('zero',d[k]&d.clean&(d.o_flag_bits==0)),('shared',d.o&d.n&d.clean&d.sagree),('noN',d.o&~d.hasn&d.clean&(d.o_flag_bits==0)),('outsideG',d[k]&d.clean&~d.index.isin(g.index))]:
  if k=='n' and name in ['zero','noN']:continue
  s=d[cut].copy()
  print(k,name,len(s),s.index.isin(g.index).sum())
  m=s[k+'m'];a=((s[k+'_P']/365.25)**2*(s.M1+m/1047.35))**(1/3)
  for alpha in [0,1/3,1,2]:
   scale=2.7*(s.M1**alpha if alpha!=1/3 else (s.M1+m/1047.35)**alpha)
   x=np.log10(a/scale)
   for label,sel in [('all',m>0),('5-10',m<10),('10-20',m>=10),('low',s.M1<.8),('mid',s.M1.between(.8,1,inclusive='left')),('high',s.M1>=1)]:
    es=[s.loc[sel&(x>=l)&(x<h),k+'_e'].dropna().values for l,h in zip([-.225,-.075,.075],[-.075,.075,.225])]
    n=np.array(list(map(len,es)));u=np.array([e.mean() if len(e) else np.nan for e in es]);v=np.array([-.5,1,-.5]);b=[np.nan]*2
    if min(n)>=5 and alpha==1 and label in ['all','5-10','10-20']:
     b=np.quantile(sum(w*rng.choice(e,(5000,len(e))).mean(1) for w,e in zip(v,es)),[.025,.975])
    rows.append([k,name,alpha,label,sel.sum(),*((a[sel]>=5)&(a[sel]<20)).value_counts().reindex([True],fill_value=0),*n,*u,u@v,*b])
r=pd.DataFrame(rows,columns='cat cut alpha group total outer5_20 L C R eL eC eR delta lo hi'.split());r.to_csv('profiles.csv',index=False)
print(r.query("alpha==1 and (group=='all' or (cut in ['clean','zero'] and group in ['5-10','10-20']))").round(3).to_string(index=False))
print(r.query("cat=='o' and cut=='zero' and group in ['low','mid','high']")[['alpha','group','total','L','C','R']])
z=d[d.o&d.clean&(d.o_flag_bits==0)]
print(z.o_P.describe(),z.o_P.max())
print('overlap N',z.n.sum(), 'no NSS', (~z.hasn).sum())
for sample in [z,z[~z.index.isin(g.index)],z[z.om>=10]]:
 M=sample.M1.to_numpy();P=sample.o_P.to_numpy();m=sample.om.to_numpy()/1047.35
 def counts(p):
  x=np.log10(((p/365.25)**2*(M+m))**(1/3)/(2.7*M))
  return np.histogram(x,[-.225,-.075,.075,.225])[0]
 c=counts(P);null=np.array([counts(rng.permutation(P)) for _ in range(5000)])
 print(len(P),c,np.quantile(null,[.025,.5,.975],axis=0),(null[:,1]>=c[1]).mean())
s=d[d.o&d.clean].copy()
s['x']=np.log10(((s.o_P/365.25)**2*(s.M1+s.om/1047.35))**(1/3)/(2.7*s.M1))
print(pd.crosstab(pd.cut(s.x,[-.225,-.075,.075,.225]),s.o_flag_bits.astype(int)&4))
z[['M1','om','o_P','o_e','hasn','n']].assign(in_GOLD=z.index.isin(g.index)).to_csv('unflagged.csv')
