"""Narrow-period analysis and sensitivity of the fixed orbital amplitude."""
from geometry import *
from fields import RANGES,interval
from shuffle import run
from scipy.stats import spearmanr
def get(label):
 data={'earlier':'published','new':'orbit','focus':'focus'}[label]
 cat=read('inputs/'+data+'.tsv')
 x=read(('inputs/' if label=='earlier' else 'results/')+data+'_visits.tsv.gz')
 cat=cat[cat.source_id.isin(x.source_id)].copy()
 if label=='focus':cat['center']=cat.near
 return cat,x
def checks(t):
 rows=[]
 for window,q in t.groupby('center'):
  v=q.visits.median()
  for subset,g in [('all',q),('D_le_3',q[q.abs_D<=3]),('D_gt_3',q[q.abs_D>3]),('axis_SNR_ge_5',q[q.axis>=5*q.axis_error]),
    ('stable_sign',q[q.n_flip==0]),('visits_low',q[q.visits<v]),('visits_high',q[q.visits>=v]),('north',q[q.ecl_lat>=0]),('south',q[q.ecl_lat<0])]:
   if not len(g):continue
   k=int((g.C>0).sum());n=len(g);ci=binomtest(k,n).proportion_ci()
   rows.append(dict(inner=window,subset=subset,n=n,pos=k,lo=ci.low,hi=ci.high,p=binomtest(k,n).pvalue,
   positive_p=binomtest(k,n,alternative='greater').pvalue,Spos=(g.S>0).sum(),agree=(g.S*g.C>0).sum(),
   medC=g.C.median(),absC=g.absC.median(),unstable=sum(g.n_flip>0),med_b=g.equivalent.median(),abs_b=g.equivalent.abs().median(),
   q1=g.equivalent.quantile(.25),q3=g.equivalent.quantile(.75),minvis=g.visits.min(),maxvis=g.visits.max()))
 s=pd.DataFrame(rows);save(s,'focus_checks')
 m=s[s.subset=='all']
 p=fisher_exact(np.c_[m.pos,m.n-m.pos][::-1])
 print(s.round(4).to_string(index=False),p)
 save([dict(odds=p[0],two_sided=p[1])],'focus_fisher')
def focus():
 c,v=get('focus');c['sample']='focus'
 a=one_set(c,v)
 save(a,'focus_orbits')
 save([dict(inner=b,**run_rot(t,seed=568+b)) for b,t in a.groupby('center')],'focus_rotation')
 run(c.merge(a[['source_id','C']],validate='1:1'),v,'focus')
 d=read('inputs/parallax_full.tsv.gz')
 checks(a.merge(d[['source_id','abs_D','S']],validate='1:1').merge(c[['source_id','ecl_lat']],validate='1:1'))
def change():
 f=read('results/new_field.tsv').query("status=='ok'")
 old=read('inputs/earlier_fields.tsv')
 frames=[]
 for tag in ('earlier','new','focus'):
  a=read('results/'+tag+'_orbits.tsv')
  a['setname']=tag
  frames.append(a)
 a=pd.concat(frames,ignore_index=True)
 assert a.source_id.is_unique
 for l,h in [(0,2.81),(2.81,3.81),(3.81,4)]+RANGES:
  mask=a.G.between(l,h,inclusive='left')
  a.loc[mask,'field']=interval(f if l>=4 else old,l,h).offset.median()
 assert a.field.notna().all()
 # v=M v_pub, d=-M1, b_equiv=-(v.d)/(d.d). Subtracting b_field from the data
 # increases the signed fixed-track LS coefficient by b_field*(d.v)/(v.v).
 a['b_cancel']=a.equivalent/a.C**2
 a['delta_scale']=-a.field/a.b_cancel
 save(a,'sensitivity')
 summary=[]
 for (tag,run,cen),t in a.groupby(['setname','run','center']):
  for l,h in [(0,3.81),(4,5),(5,6),(6,25),(6,9),(9,12),(12,15),(15,18),(18,25)]:
   q=interval(t,l,h)
   if len(q)<3:continue
   summary.append(dict(sample=tag,run=run,central=cen,lo=l,hi=h,n=len(q),positive=(q.C>0).sum(),
   b_med=q.equivalent.median(),b_abs=q.equivalent.abs().median(),cancel_abs=q.b_cancel.abs().median(),
   delta=q.delta_scale.median(),delta_abs=q.delta_scale.abs().median(),p90=q.delta_scale.abs().quantile(.9),
   reduced=(q.delta_scale<0).sum(),field=q.field.median()))
 save(summary,'amplitude')
if __name__=='__main__':
 focus()
 if '--only' not in sys.argv:change()
