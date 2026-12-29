from model import *
import pandas as pd,glob
def group():
 e=pd.read_csv('effect',sep=' ',names='k chain step lp delta plx Gother GB AL GRV APO SED SPEC power alpha K'.split())
 e.to_csv('effects.csv',index=False)
 r=pd.read_csv('bridges',sep=' ',names='k chain fold Z ESS1 ESS2 overlap'.split())
 print(r.groupby('k').Z.agg(['median','min','max','size']).round(2))
 print('step check');print(e.assign(bad=(abs(e.delta)>1)).groupby('k').bad.agg(['mean','sum','size']))
 print(e.groupby('k')[['Gother','GB','AL','GRV','APO','SED','SPEC','power','alpha','K']].median().round(4).to_string())
 print('good');print(e[abs(e.delta)<1].groupby('k')[['power','alpha','K']].quantile([.16,.5,.84]).round(4))
 a=pd.DataFrame([np.loadtxt(p) for p in sorted(glob.glob('runs/*.txt'))],columns='k chain step h years flag stop max_dE max_da seconds'.split())
 a.to_csv('stability.csv',index=False)
 for y,g in a.groupby('years'):
  print(y,pd.crosstab(g.k,g.flag))
 for k in (22,31,32,23,33):
  v=np.concatenate([np.loadtxt('weights%d_%d.txt'%(k,j),ndmin=2)[:,1] for j in range(3)])
  print(k,'ln ratio',round(logsumexp(v)-np.log(12000 if k==32 else 2400),3),'ESS',round(np.exp(2*logsumexp(v)-logsumexp(2*v)),2))
if __name__=='__main__':group()
