"""Test the *handed* ellipse shape separately from its orientation and sign."""
from geometry import read,save,pd,np
from scipy.stats import spearmanr,rankdata,binomtest
from pathlib import Path
def stats(t,nmc=0,seed=122):
 x=t.sun.values;y=t.traversal.values
 rho,p=spearmanr(x,y)
 out=dict(n=len(t),positive=int((t.S>0).sum()),same_turn=int((x*y>0).sum()),rho=rho,p=p,
          mismatch=np.median(abs(y-x)),reversed_mismatch=np.median(abs(y+x)),median_abs_S=t.S.abs().median())
 if nmc:
  # Null permutes the inclination-to-location association, preserving the two margins.
  rng=np.random.default_rng(seed)
  rand=[];dev=[]
  rx=rankdata(x);rx=(rx-rx.mean())/np.linalg.norm(rx-rx.mean())
  ry=rankdata(y);ry=(ry-ry.mean())/np.linalg.norm(ry-ry.mean())
  for j in range(0,nmc,100):
   idx=rng.permuted(np.tile(np.arange(len(t)),(min(100,nmc-j),1)),axis=1)
   rand.extend(ry[idx]@rx)
   dev.extend(np.median(abs(y[idx]-x),axis=1))
  out.update(permutation_p=(1+sum(np.array(rand)>=rho))/(nmc+1),random_mismatch=np.median(dev),
    null_lo=np.quantile(dev,.025),null_hi=np.quantile(dev,.975),mismatch_p=(1+sum(np.array(dev)<=out['mismatch']))/(nmc+1),draws=nmc)
 return out
def selected():
 t=read('inputs/parent_catalog.tsv.gz')
 assert len(t)==19569 and t.source_id.is_unique
 assert (t.G.isna()==t.ecl_lat.isna()).all()
 t=t[t.G.notna()].copy()
 t['traversal']=(t.b_thiele_innes*t.f_thiele_innes-t.a_thiele_innes*t.g_thiele_innes)/t.semi_major_axis**2
 np.testing.assert_allclose(t.traversal,-np.cos(np.deg2rad(t.inclination)),atol=1e-9)
 t['sun']=np.sin(np.radians(t.ecl_lat))
 a=set(read('inputs/published.tsv').source_id)
 b=set(read('inputs/orbit.tsv').source_id)
 assert not a&b and a|b<=set(t.source_id)
 t['cohort']=np.select([t.source_id.isin(a),t.source_id.isin(b)],['earlier','new'],default='outside')
 return t
def main():
 t=selected()
 save(t[['source_id','period','center','G','run','cohort','inclination','ecl_lat','traversal','sun','S']],'shapes')
 labels=[];u=t[(t.run=='main')&(t.G>=6)]
 for scope,a in [('full',t),('outside',u[u.cohort=='outside']),('new',u[u.cohort=='new']),('earlier',u[u.cohort=='earlier']),('precise',t[t.significance>=5])]:
  for run,z in a.groupby('run'):
   ranges=[(6,25)]
   if scope in ('full','precise'):ranges+=[(0,3.81),(0,4),(4,5),(5,6),(4,6)]
   if scope in ('full','outside'):ranges+=[(6,9),(9,12),(12,15),(15,18),(18,25)]
   for l,h in ranges:
    w=z[(z.G>=l)&(z.G<h)]
    for period,sub in [('central',w[w.center]),('adjacent',w[~w.center]),('near',w[(w.period>=350)&(w.period<380)])]:
     if len(sub)<5:continue
     q=stats(sub,4999 if scope in ('full','outside','new') and (l,h) in [(6,25),(0,3.81),(4,5),(5,6)] and period!='near' else 0,420+len(labels))
     labels.append(dict(sample=scope,run=run,lo=l,hi=h,period=period,**q))
     if scope in ('full','outside','new') and (l,h) in [(6,25),(0,3.81),(4,5),(5,6)]:
      print(scope,run,l,h,period,len(sub),'rho, same fraction, mismatch, shuffled, p',np.round([q['rho'],q['same_turn']/len(sub),q['mismatch'],q.get('random_mismatch',0),q.get('permutation_p',0)],4))
 save(labels,'shape_stats')
if __name__=='__main__':main()
