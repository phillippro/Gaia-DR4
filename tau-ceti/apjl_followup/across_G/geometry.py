"""Compare the signed track cosine with actual-scan, fixed-orbit rotations."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import binomtest, fisher_exact
from check_geometry import residual
import sys
def read(name):return pd.read_table(name,dtype=dict(source_id=str,transit_id=str),float_precision='round_trip')
def save(a,name):
 pd.DataFrame(a).to_csv('results/'+name+'.tsv',sep='\t',index=False,float_format='%.14g',lineterminator='\n')
sky=['east','north','mu_e','mu_n','pf']
def projection(x,r):
 t=x.year_offset.values*365.25
 H=x[sky].values
 m=2*np.pi*((t-r.t_periastron)/r.period%1.)
 lo,hi=np.zeros_like(m),np.full_like(m,2*np.pi)
 for _ in range(54):
  E=(lo+hi)*.5
  mask=(E-r.eccentricity*np.sin(E)<m)
  lo=np.where(mask,E,lo);hi=np.where(mask,hi,E)
 u=np.cos(E)-r.eccentricity
 w=np.sqrt(1-r.eccentricity**2)*np.sin(E)
 east=u*r.b_thiele_innes+w*r.g_thiele_innes
 north=u*r.a_thiele_innes+w*r.f_thiele_innes
 y=1e3*(H[:,0]*east+H[:,1]*north)
 rot=1e3*(H[:,0]*north-H[:,1]*east)
 v,z,d=residual(H,np.c_[y,rot,-np.ones(len(H))]).T
 unit=d/np.linalg.norm(d)
 C=(v@unit)/np.linalg.norm(v)
 angle=np.arange(4096)*np.pi/4096
 ca=np.cos(angle);sa=np.sin(angle)
 cs=(ca*(v@unit)+sa*(z@unit))/np.sqrt(ca*ca*(v@v)+sa*sa*(z@z)+2*ca*sa*(v@z))
 assert abs(cs[0]-C)<1e-9
 weight=H[:,0]**2+H[:,1]**2
 assert np.isfinite(cs).all() and weight.min()>.9
 # Check the scale a published track would imply for a constant alone.
 b=-(v@d)/(d@d)
 # Independent visit-group sensitivity for C
 vals=[]
 for g in np.unique(x.group):
  sel=x.group.values!=g
  if sel.sum()<7 or np.linalg.matrix_rank(H[sel])<5:continue
  h,k=residual(H[sel],np.c_[y[sel],-np.ones(sum(sel))]).T
  vals.append((h@k)/(np.linalg.norm(h)*np.linalg.norm(k)))
 return dict(source_id=r.source_id,G=r.G,run=r.run,sample=r.sample,period=r.period,center=r.center,strict=getattr(r,'strict_sample',None),
   eccentricity=r.eccentricity,axis=r.semi_major_axis,axis_error=r.semi_major_axis_error,visits=len(x),C=C,
   equivalent=b,absC=abs(C),mean_rot=np.mean(abs(cs)),median_rot=np.median(abs(cs)),percentile=np.mean(abs(cs)<abs(C)),
   n_flip=sum(np.sign(C)!=np.sign(vals)),range_lo=min(vals),range_hi=max(vals),vx=v@unit,zx=z@unit,vv=v@v,zz=z@z,vz=v@z)
def one_set(cat,visits):
 lookup={sid:g for sid,g in visits.groupby('source_id',sort=False)}
 assert len(cat)==cat.source_id.nunique() and set(cat.source_id)==set(lookup)
 out=pd.DataFrame([projection(lookup[r.source_id],r) for r in cat.itertuples()])
 if 'C' in cat:np.testing.assert_allclose(out.C,cat.C.values,atol=2e-7)
 return out
def run_rot(a,reps=20000,seed=3058):
 # Uniform node rotation. Absolute cosines are periodic over pi.
 rng=np.random.default_rng(seed)
 p,q,A,B,K=[a[x].values for x in ('vx','zx','vv','zz','vz')]
 sims=[]
 for j in range(0,reps,500):
  u=rng.random((min(500,reps-j),len(a)))*np.pi
  c=np.cos(u);s=np.sin(u)
  r=np.abs(p*c+q*s)/np.sqrt(A*c*c+B*s*s+2*K*c*s)
  sims.extend(np.median(r,axis=1))
 sims=np.array(sims)
 n=len(a);neg=int((a.C<0).sum())
 return dict(n=n,pos=n-neg,neg=neg,neg_p=binomtest(neg,n,.5,alternative='greater').pvalue,
   sign_p=binomtest(neg,n).pvalue,median_C=a.C.median(),observed=a.absC.median(),
   rot_med=np.median(sims),rot_lo=np.quantile(sims,.025),rot_hi=np.quantile(sims,.975),
   upper_p=(1+sum(sims>=a.absC.median()))/(1+reps),lower_p=(1+sum(sims<=a.absC.median()))/(1+reps),
   high=(a.absC>=.8).sum(),unstable=(a.n_flip>0).sum(),median_equivalent=a.equivalent.median(),med_abs_equiv=a.equivalent.abs().median())
def statistics(a,name):
 rows=[]
 for j,(label,t) in enumerate(a.groupby('sample',sort=True)):
  for k,(lo,hi) in enumerate(([(0,3.81),(0,4),(3.81,4),(4,5),(5,6),(4,6)] if label=='bright OA' else [(6,25),(6,9),(9,12),(12,15),(15,18),(18,25)])):
   for run in ['supp','main']:
    for central in (True,False):
     g=t[(t.run==run)&(t.G>=lo)&(t.G<hi)&(t.center==central)]
     if not len(g):continue
     z=dict(sample=label,run=run,lo=lo,hi=hi,center=central,**run_rot(g,seed=3021+100*j+10*k+2*(run=='main')+central))
     rows.append(z)
 s=pd.DataFrame(rows)
 save(s,name)
 print(s[(s.center)&((s.run=='supp')|(s.hi==25))][['sample','run','lo','hi','n','pos','neg','neg_p','observed','rot_med','rot_lo','rot_hi','upper_p','unstable','med_abs_equiv']].round(4).to_string(index=False))
def main():
 if '--new' not in sys.argv:
  a=one_set(read('inputs/published.tsv'),read('inputs/published_visits.tsv.gz'))
  save(a,'earlier_orbits')
  statistics(a,'earlier_rotations')
  g=a[(a['sample']=='bright OA')&(a.run=='supp')&a.center]
  bright=g[g.G<3.81];f=g[g.G.between(4,5,inclusive='left')]
  assert (bright.C>0).sum()==len(bright)==28
  print('Positive counts compared with bright reference',fisher_exact([[(x.C>0).sum(),(x.C<0).sum()] for x in (bright,f)]))
 else:
  c=read('inputs/orbit.tsv')
  v=read('results/orbit_visits.tsv.gz')
  c=c[c.source_id.isin(v.source_id)].copy()
  c['sample']='new faint OA'
  new=one_set(c,v)
  save(new,'new_orbits')
  statistics(new,'new_rotations')
if __name__=='__main__':main()
