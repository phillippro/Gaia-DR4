"""Offline teaching search. Box statistics are exploratory, not discovery significances.
Examples: python search.py TIC384159646-01 --n 10
          python search.py TIC224279805-01 --test 100 --pmin 17
          python search.py TIC161686293-01 --pmin 30 --test 50
"""
from pathlib import Path
import numpy as np, pandas as pd, argparse
ROOT=Path(__file__).resolve().parent
def load(signal):
 cat=pd.read_csv(ROOT/'data/all.csv').set_index('signal')
 if signal not in cat.index: raise ValueError('Use the signal column, e.g. KIC7204722-01')
 r=cat.loc[signal];a=pd.read_csv(ROOT/'data/gaia_fov.csv.gz')
 x=a[(a.gaia_dr4==r.gaia_dr4)&a.keep_g].sort_values('g_bjd_tdb').copy()
 if x.empty:raise ValueError('No usable G visits')
 if r.match_status=='hold':print('WARNING: host attribution on hold')
 return r,x
def residual(t,t0,P):
 n=np.rint((t-t0)/P).astype(int)
 return (t-t0-n*P)*24,n
def grid(r,t,pmin=30.,pmax=2000.,n=None):
 if pmin<=0 or pmax<pmin: raise ValueError('Check period bounds')
 dt=t-r.t1_bjd;h=r.duration_h/48
 if r.kind=='duo':
  nn=np.arange(1,int(r.spacing_d/pmin)+1) if n is None else np.array([n])
  if (nn<=0).any():raise ValueError('n must be positive')
  p=r.spacing_d/nn
  return np.unique(p[p<=pmax] if n is None else p)
 if n is not None:raise ValueError('Use --n only for a duo')
 if pmin<1:raise ValueError('For a mono use at least 1 day or change the grid for a short-period search')
 d=abs(dt);j=np.arange(1,int((d.max()+h)/pmin)+1)
 # Exact boundary enumeration for a fixed-width, fixed-T0 box. Do not count cycle zero.
 edges=np.r_[((d[:,None]-h)/j).ravel(),((d[:,None]+h)/j).ravel()]
 edges=np.unique(np.r_[pmin,edges[(edges>pmin)&(edges<pmax)],pmax])
 return (edges[1:]+edges[:-1])/2
def scan(r,x,pmin,pmax,n=None,tests=0,seed=781,all_aliases=False):
 t=x.g_bjd_tdb.to_numpy();y=x.g_drop_ppt.to_numpy();s=x.g_sigma_ppt.to_numpy()
 periods=grid(r,t,pmin,pmax,n)
 if r.kind=='duo' and not all_aliases and n is None:
  w=pd.read_csv(ROOT/'data/duo_windows.csv')
  u=w.loc[(w.signal==r.name)&~w.below_H24_min&~w.below_M26_min&(w.kepler_extra_windows.fillna(0)==0)]
  periods=periods[np.isin(np.rint(r.spacing_d/periods).astype(int),u.n)]
 if not len(periods):raise ValueError('No trials under these bounds. Try --all-aliases.')
 off,cycles=residual(t[None,:],r.t1_bjd,periods[:,None])
 inside=(abs(off)<=r.duration_h/2)&(cycles!=0)
 if r.kind=='duo':inside &= (cycles!=np.rint(r.spacing_d/periods)[:,None])
 # A whole plateau can have the same visits. Keep timing aliases but rank by unique visit set.
 count=inside.sum(1)
 covered=(count>0)&(count<len(t))
 if not covered.any():return pd.DataFrame(),{}
 ids=np.where(covered)[0];mat=inside[ids]
 shapes,idx,group=np.unique(mat,axis=0,return_index=True,return_inverse=True)
 group=group.flatten()
 def estimate(v,e):
  w=1/e**2
  wi=shapes@w;wo=w.sum()-wi;ai=shapes@(w*v)
  dep=ai/wi-((w*v).sum()-ai)/wo
  return dep,dep/np.sqrt(1/wi+1/wo)
 depth,z=estimate(y,s)
 result=pd.DataFrame(dict(P_trial_d=periods[ids],FoV=count[ids],cycles=[len(np.unique(c[m])) for c,m in zip(cycles[ids],mat)],drop_ppt=depth[group],box_stat=z[group],visit_set=group))
 if r.kind=='duo':result.insert(0,'n',np.rint(r.spacing_d/result.P_trial_d).astype(int))
 if r.kind=='duo':
  sampling=pd.read_csv(ROOT/'data/duo_windows.csv')
  sampling=sampling.loc[sampling.signal==r.name,['n','below_H24_min','below_M26_min','kepler_extra_windows']]
  result=result.merge(sampling,on='n',how='left')
 result=result.sort_values('box_stat',ascending=False,kind='stable')
 info={'tested_intervals_or_aliases':len(periods),'covered':len(ids),'distinct_visit_sets':len(shapes)}
 if tests:
  rng=np.random.default_rng(seed);null=[]
  # Shift full observing blocks, keeping flux/error pairs together. This is a diagnostic.
  blocks=np.split(np.arange(len(t)),np.where(np.diff(t)>1)[0]+1)
  if len(blocks)<2:raise ValueError('insufficient visit blocks')
  for _ in range(tests):
   ii=np.concatenate([blocks[j] for j in rng.permutation(len(blocks))])
   null.append(estimate(y[ii],s[ii])[1].max())
  info['permuted_max_ge']=float((1+np.sum(np.array(null)>=z.max()-1.e-9))/(1+tests))
  # Inject random trial transits into permuted real residuals. Check the top visit set.
  sampled=correct=0
  for _ in range(tests):
   if r.kind=='duo':P=rng.choice(periods)
   else:P=np.exp(rng.uniform(np.log(pmin),np.log(pmax)))
   rr,nn=residual(t,r.t1_bjd,P);truth=(abs(rr)<=r.duration_h/2)&(nn!=0)
   if r.kind=='duo':truth&=(nn!=round(r.spacing_d/P))
   if not truth.any():continue
   sampled+=1
   ii=np.concatenate([blocks[j] for j in rng.permutation(len(blocks))])
   zz=estimate(y[ii]+r.depth_ppt*truth,s[ii])[1]
   correct+=int(np.array_equal(shapes[np.argmax(zz)],truth) and zz.max()>np.quantile(null,.95))
  info.update(injected=tests,sampled=sampled,top_set_above_null95=correct)
 return result,info
def main():
 a=argparse.ArgumentParser(description=__doc__);a.add_argument('signal');a.add_argument('--n',type=int);a.add_argument('--pmin',type=float);a.add_argument('--pmax',type=float,default=2000);a.add_argument('--test',type=int,default=0);a.add_argument('--seed',type=int,default=781);a.add_argument('--save',action='store_true');a.add_argument('--all-aliases',action='store_true');args=a.parse_args()
 r,x=load(args.signal)
 pmin=args.pmin if args.pmin is not None else (30. if r.kind=='mono' else 10.)
 print(r.host,r.kind,r.gaia_dr4,len(x),'good G visits')
 result,info=scan(r,x,pmin,args.pmax,args.n,args.test,args.seed,args.all_aliases)
 if not len(result):print('No independent Gaia repeat window sampled at these trials.');return
 print(info);print(result.drop_duplicates('visit_set').head(8).round(7).to_string(index=False))
 dx,n=residual(x.g_bjd_tdb.to_numpy(),r.t1_bjd,result.P_trial_d.iloc[0])
 x['offset_h']=dx;x['cycle']=n
 print('Top nominal trial, shown as one of the possible aliases')
 print(x.loc[np.abs(dx)<=r.duration_h/2,['visit','cycle','offset_h','g_bjd_tdb','g_drop_ppt','g_sigma_ppt','bp_drop_ppt','keep_bp','rp_drop_ppt','keep_rp','af_outlier']].round(5).to_string(index=False))
 if args.save:result.to_csv(args.signal+'_trials.csv',index=False)
if __name__=='__main__':main()
