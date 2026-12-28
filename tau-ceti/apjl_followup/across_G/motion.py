"""How much fitted circular motion changes under the independent field predictions."""
from fields import read,save,np,pd,interval,stats,RANGES
from geometry import sky
from check_geometry import residual
from pathlib import Path
import sys
def assess(x,b):
 H=x[sky].values;y=x['median'].values;t=x.year_offset.values
 n=len(t)
 YY=residual(H,np.c_[y,np.ones(n)])
 val=[]
 for p in [250,365.25,385.2,480]:
  phi=2*np.pi*365.25*t/p
  A=np.column_stack([H[:,:2]*np.cos(phi)[:,None],H[:,:2]*np.sin(phi)[:,None]])
  B=residual(H,A)
  u,v=np.linalg.qr(B,mode='reduced')
  assert np.min(abs(np.diag(v)))>1e-6
  ell=u.T@YY
  raw=np.linalg.norm(ell[:,0])/np.sqrt(n)
  corrected=np.linalg.norm(ell[:,0]-b*ell[:,1])/np.sqrt(n)
  response=np.sum(ell[:,1]**2)/np.sum(YY[:,1]**2)
  val.append(dict(period=p,raw=raw,corrected=corrected,gain=raw-corrected,response=response))
 return val
def gain_summary(r,seed):
 y=r.gain.values
 v=stats(y,seed,5000)
 return dict(**v,raw=np.median(r.raw),corrected=np.median(r.corrected),efficiency=r.response.median())
def main(partial=False):
 d='tmp/' if partial else 'results/'
 stars=read(d+'new_field.tsv').query("status=='ok'").set_index('source_id')
 rows=[]
 for tag in ('bright','faint'):
  v=read(d+tag+'_visits.tsv.gz')
  for sid,q in v.groupby('source_id',sort=False):
   if partial and sid not in stars.index: continue
   s=stars.loc[sid]
   for r in assess(q,s.prediction):rows.append(dict(source_id=sid,G=s.G,prediction=s.prediction,**r))
 r=pd.DataFrame(rows)
 if not partial:assert r.source_id.nunique()==len(stars) and len(r)==4*len(stars)
 r.to_csv(d+'motion.tsv',sep='\t',index=False,float_format='%.13g')
 summary=[]
 for i,(l,h) in enumerate(RANGES+[(4,5),(5,6),(6,9),(6,25),(9,15),(15,25)]):
  for p,w in interval(r,l,h).groupby('period'):
   summary.append(dict(lo=l,hi=h,period=p,**gain_summary(w,604+i+int(p))))
 tab=pd.DataFrame(summary)
 tab.to_csv(d+'motion_summary.tsv',sep='\t',index=False,float_format='%.13g')
 print(tab[(tab.lo==4)&(tab.hi==5)].round(4).to_string(index=False))
if __name__=='__main__':main('--partial' in sys.argv)
