"""Break the link between a track and a star's sky location within a stratum."""
from geometry import read,save,pd,np
from pathlib import Path
import sys
from scipy.stats import binomtest
from geometry import sky
def matrix(cat,lookup):
 # Row = host observations. Column = published orbit assigned to those observations.
 par=cat[['period','t_periastron','eccentricity','b_thiele_innes','a_thiele_innes','g_thiele_innes','f_thiele_innes']].values.T
 per,t0,e,B,A,G,F=par
 result=[]
 for sid in cat.source_id:
  obs=lookup[sid]
  X=obs[sky].values
  Q=np.linalg.qr(X,mode='reduced')[0]
  m=(2*np.pi/per)*(365.25*obs.year_offset.values[:,None]-t0)
  m=(m+np.pi)%(2*np.pi)-np.pi
  E=m+.85*e*np.sign(m)
  for _ in range(18):
   d=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
   E-=d
   if np.max(abs(d))<1e-12:break
  assert np.max(abs(E-e*np.sin(E)-m))<1e-9
  xx=np.cos(E)-e;yy=np.sqrt(1-e**2)*np.sin(E)
  y=X[:,0:1]*(xx*B+yy*G)+X[:,1:2]*(xx*A+yy*F)
  v=y-Q@(Q.T@y)
  d=-np.ones(len(y));d-=Q@(Q.T@d)
  result.append((d@v)/(np.linalg.norm(v,axis=0)*np.linalg.norm(d)))
 r=np.array(result)
 np.testing.assert_allclose(r.diagonal(),cat.C,atol=1e-7)
 return r
def run(cat,visits,label):
 g=cat.copy()
 g['bin']=np.select([g.G<3.81,g.G<4,g.G<5,g.G<6,g.G<9,g.G<12,g.G<15,g.G<18],[0,3.81,4,5,6,9,12,15],default=18)
 lookup={key:z for key,z in visits.groupby('source_id',sort=False)}
 rng=np.random.default_rng(24680)
 rows=[];records=[];mcs={}
 for (run,k,c),t in g.groupby(['run','bin','center']):
  if len(t)<2:continue
  C=matrix(t,lookup); n=len(t)
  # Independent random bijections without excluding the observed assignment.
  permutations=rng.permuted(np.tile(np.arange(n),(9999,1)),axis=1)
  values=C[np.arange(n),permutations]
  obs=C.diagonal()
  for j,row in enumerate(t.itertuples()):
   records.append(dict(source_id=row.source_id,run=run,band=k,center=c,G=row.G,C=C[j,j],
   null_median=np.median(abs(C[:,j])),percentile=np.mean(abs(C[:,j])<=abs(C[j,j]))))
  def report(what,k,obs,values):
   m=np.median(abs(values),axis=1);u=np.median(abs(obs))
   p=(1+(m>=u-1e-12).sum())/(1+len(m))
   return dict(sample=label,run=run,band=what,lo=k,center=c,n=len(obs),obs=u,med=np.median(m),lo95=np.quantile(m,.025),hi95=np.quantile(m,.975),
         p=p,indiv_pos=sum(obs>0),mean_abs=np.mean(abs(obs)),avg_null=np.mean(abs(values)))
  rows.append(report(str(k),k,obs,values))
  if k>=6:mcs.setdefault((run,c),[]).append((obs,values))
 for (run,c),pieces in mcs.items():
  obs=np.concatenate([x[0] for x in pieces])
  z=np.column_stack([x[1] for x in pieces])
  rows.append(report('all_faint',6,obs,z))
 save(rows,'swap_'+label)
 save(records,'swapped_sources_'+label)
 s=pd.DataFrame(rows)
 print(s[s.center&((s.run=='supp')|(s.band=='all_faint'))].round(5).to_string(index=False))
if __name__=='__main__':
 if '--new' in sys.argv:
  v=read('results/orbit_visits.tsv.gz')
  a=read('inputs/orbit.tsv').merge(read('results/new_orbits.tsv')[['source_id','C']],on='source_id',validate='1:1')
  run(a,v,'new')
 else:
  run(read('inputs/published.tsv'),read('inputs/published_visits.tsv.gz'),'earlier')
