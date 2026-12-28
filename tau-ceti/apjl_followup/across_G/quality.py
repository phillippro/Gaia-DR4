"""Comparison to the underlying astrometric solution and robustness checks."""
from fields import *
from reduce import tab
def single():
 q=pd.concat([pd.read_csv('raw/single_%d.csv'%j,dtype={'source_id':str}) for j in range(10)])
 assert q.source_id.is_unique and set(q.source_id)==set(pd.concat([tab(k) for k in ['bright','faint']]).source_id)
 return q.rename(columns={'ruwe':'single_ruwe','astrometric_n_good_obs_al':'single_count'})
def assess():
 f=single()
 x=read('results/new_field.tsv').merge(f,validate='1:1',on='source_id')
 assert (x.ngood==x.single_count).all()
 x['mismatch']=x.ngood!=x.catalog_count
 x['f1']=x.common-.5*x.delta
 x['f2']=x.common+.5*x.delta
 save(x,'matched_fields')
 a=x[x.status=='ok']
 summary=[]
 for i,(l,h) in enumerate(RANGES+[(4,5),(5,6),(6,9),(9,15),(15,25)]):
  z=interval(a,l,h)
  s=dict(lo=l,hi=h,n=len(z),adopted_difference=z.mismatch.sum())
  for j,(name,q) in enumerate([('quiet',z[z.single_ruwe<1.4].offset),('match',z[~z.mismatch].offset),('precise',z[z.single_ruwe<1.2].offset),
     ('f1',z.f1),('f2',z.f2),('difference',z.delta),('dual',z.common),('saturated',z.sat_mean),('unsaturated',z[z.saturation<.05].offset),
     ('early_to_late',z.late.abs()-(z.late-z.early).abs())]):
   r=stats(q,4200+20*i+j,5000)
   s.update({name+'_'+k:v for k,v in r.items()})
  summary.append(s)
 t=pd.DataFrame(summary)
 t.loc[:9,'diff_holm']=holm(t.iloc[:10].difference_p)
 save(t,'quality')
 print(t[['lo','hi','n','adopted_difference','quiet_n','quiet_med','quiet_low','quiet_high','f1_med','f2_med','difference_med','diff_holm']].round(3).to_string(index=False))
 print('all-source count matches',len(x),'adopted table differs',x.mismatch.sum())
if __name__=='__main__':assess()
