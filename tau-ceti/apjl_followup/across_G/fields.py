"""Primary analysis using an independently selected random sample of Gaia sources."""
from geometry import *
from scipy.stats import spearmanr,rankdata
from collections import OrderedDict
def holm(ps):
 p=np.array(ps);k=p.argsort()
 q=np.minimum(1.,np.maximum.accumulate(p[k]*(len(p)-np.arange(len(p)))))
 return q[k.argsort()]
RANGES=[(4,4.5),(4.5,5),(5,5.5),(5.5,6),(6,7),(7,9),(9,12),(12,15),(15,18),(18,25)]
def interval(x,lo,hi):return x[(x.G>=lo)&(x.G<hi)]
def stats(a,seed,draws=10000):
 y=np.asarray(a,dtype=float);y=y[np.isfinite(y)]
 if not len(y):return dict(n=0)
 rng=np.random.default_rng(seed)
 med=np.median(y);m=[]
 for _ in range(draws//500):m.extend(np.median(rng.choice(y,(500,len(y))),axis=1))
 q=np.percentile(m,[2.5,97.5]);k=sum(y>0);nz=sum(y!=0)
 return dict(n=len(y),med=med,low=q[0],high=q[1],pos=k,p=binomtest(k,nz).pvalue if nz else 1.0)
def predict(a,old):
 a=a.copy()
 for lo,hi in RANGES:
  b=interval(old,lo,hi)
  if len(b)==0:raise ValueError((lo,hi))
  a.loc[(a.G>=lo)&(a.G<hi),'prediction']=b.offset.median()
 assert a.prediction.notna().all()
 a['raw_abs']=a.offset.abs()
 a['corr_abs']=(a.offset-a.prediction).abs()
 a['change']=a.raw_abs-a.corr_abs
 a['octant']=((a.lon%360)//90+4*(a.lat>=0)).astype(int)
 a['temporal']=(a.early-a.late).abs()
 return a
def one(a,lo,hi,seed):
 t=interval(a,lo,hi)
 z=t[t.status=='ok'].copy()
 if len(z)==0:return {}
 res=dict(lo=lo,hi=hi,requested=len(t),visits=int(z.visits.sum()),ccds=int(z.nccd.sum()),**stats(z.offset,seed))
 for j,key in enumerate(['weighted','common','delta','offset_col','sat_single','change','early','late','low_ruwe']):
  u=z[z.ruwe<1.4].offset if key=='low_ruwe' else z[key] if key in z else []
  vals=stats(u,seed+100+j,draws=5000)
  res.update({key+'_'+v:q for v,q in vals.items() if v not in ('pos','p')})
 octmed=z.groupby('octant').offset.median()
 octjack=np.array([z[z.octant!=k].offset.median() for k in range(8)])
 h=z.dropna(subset=['early','late'])
 u=z.dropna(subset=['color','offset'])
 rho,pp=spearmanr(u.color,u.offset) if len(u)>4 else (np.nan,np.nan)
 s,p=spearmanr(h.early,h.late) if len(h)>4 else (np.nan,np.nan)
 res.update(posit_oct=int((octmed>0).sum()),noct=len(octmed),oct_min=octjack.min(),oct_max=octjack.max(),
  sat=z.saturation.mean(),gate=z.gate4.mean(),sat_full=int((z.saturation==1).sum()),gate_full=int((z.gate4==1).sum()),
  raw=z.raw_abs.median(),corrected=z.corr_abs.median(),improve=int((z.change>0).sum()),frac_improve=(z.change>0).mean(),
  col_rho=rho,col_p=pp,repeat_n=len(h),repeat_rho=s,repeat_p=p,
  q25=z.offset.quantile(.25),q75=z.offset.quantile(.75),mad=(z.offset-z.offset.median()).abs().median(),
  offset_saturated=z.loc[z.saturation>=.95,'offset'].median(),offset_gate=z.loc[z.gate4>=.95,'offset'].median())
 return res
def run(partial=False):
 folder='tmp' if partial else 'results'
 old=read('inputs/earlier_fields.tsv')
 t=pd.concat([read(folder+'/'+k+'_fits.tsv') for k in ['bright','faint']],ignore_index=True)
 assert t.source_id.is_unique and not set(t.source_id)&set(old.source_id)
 if not partial:assert len(t)==960
 out=predict(t,old)
 def write(x,n):
  pd.DataFrame(x).to_csv(folder+'/'+n+'.tsv',sep='\t',index=False,float_format='%.12g')
 write(out,'new_field')
 oldsum=[]
 for j,(l,h) in enumerate([(0,2.81),(2.81,3.81),(3.81,4)]+RANGES+[(4,5),(5,6),(6,9)]):
  q=interval(old,l,h)
  oldsum.append(dict(lo=l,hi=h,**stats(q.offset,3000+j)))
 write(oldsum,'earlier_field_stats')
 rows=[];octants=[]
 bands=RANGES+[(4,5),(5,6),(6,9),(4,6),(9,15),(15,25),(6,25)]
 for j,(l,h) in enumerate(bands):
  r=one(out,l,h,9000+20*j)
  if not r:continue
  r['primary_bin']=j<len(RANGES)
  rows.append(r)
  for k,v in interval(out,l,h).query('status=="ok"').groupby('octant'):
   octants.append(dict(lo=l,hi=h,octant=k,n=len(v),med=v.offset.median(),weighted=v.weighted.median()))
 a=pd.DataFrame(rows)
 a.loc[a.primary_bin,'holm']=holm(a[a.primary_bin].p)
 write(a,'field_stats');write(octants,'octant')
 print(a[['lo','hi','n','med','low','high','pos','p','holm','weighted_med','low_ruwe_med','common_med','delta_med','posit_oct','raw','corrected','improve']].round(4).to_string(index=False))
 print('4-5 positive one-sided',binomtest(int(a[(a.lo==4)&(a.hi==5)].iloc[0].pos),int(a[(a.lo==4)&(a.hi==5)].iloc[0].n),alternative='greater').pvalue)
 # Compare populations with separate bootstrap resampling. Preserve the declared 4–5 estimand.
 z=out[out.status=='ok']
 contrasts=[]
 rng=np.random.default_rng(767)
 for l,h,l2,h2 in [(4,5,5,6),(4,5,6,9),(5,6,6,9),(4,4.5,4.5,5),(6,7,7,9),(9,12,12,15)]:
  x=interval(z,l,h).offset.values;y=interval(z,l2,h2).offset.values
  if min(len(x),len(y))==0:continue
  u=np.concatenate([np.median(rng.choice(x,(500,len(x))),axis=1)-np.median(rng.choice(y,(500,len(y))),axis=1) for j in range(20)])
  contrasts.append(dict(lo=l,hi=h,lo2=l2,hi2=h2,difference=np.median(x)-np.median(y),low=np.percentile(u,2.5),high=np.percentile(u,97.5)))
 write(contrasts,'contrasts')
if __name__=='__main__':run('--partial' in sys.argv)
