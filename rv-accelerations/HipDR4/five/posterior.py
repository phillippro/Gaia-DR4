"""Pool independent SMC normalizing constants in linear space. Save all weighted particles."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.special import logsumexp
from extra import assess,velocity,data
from geometry import companion
from extended import imaging
from bayes import TARGETS,DIM
from windows import centres
out=Path('tables')
fields=['P','ecc','M0','cos_i','node','omega','photocentre_au','K']
def raw(folder,h,k):
 files=sorted(Path(folder).glob(f'{h}_{k}_*.npz'))
 rows=[];diagnostics=[]
 for f in files:
  d=np.load(f);t=d['trace'];z=t[-1,1];s=int(d['seed']);b=d['orbit']
  diag=dict(hip=h,model=k,group=folder,seed=s,n=len(b),levels=len(t),logZ=z,null=float(d['null']),
            acceptance=t[-1,2],families=int(t[-1,3]),max_lnL=t[-1,4])
  diagnostics.append(diag)
  a=pd.DataFrame(b[:,0],columns=fields)
  if b.shape[1]==2:
   for j,key in enumerate(fields):a['inner_'+key]=b[:,1,j]
  a['seed']=s;a['logZ_run']=z;a['M1']=d['M1'];a['q']=d['q'];a['q_in']=d['inner']
  if k in ['twin','stellar','mixed']:a['blend']=d['x'][:,-1]
  for j,key in enumerate(['ln_al','ln_rv','parallax','chi_al','chi_rv','eparallax']):a[key]=d['like'][:,j]
  a['ln_phot']=d['photo'];a['ln_hist']=assess(h,b,('none' if folder=='chains' else 'free' if folder=='freewin' else 'cal'))
  if folder=='imagefit':a['ln_position']=skyweight(a)
  rows.append(a)
 if not rows:return None,None
 return pd.concat(rows,ignore_index=True),diagnostics
def orbit(a):
 b=a[fields].values[:,None,:]
 if 'inner_P' in a:b=np.concatenate([b,a[['inner_'+f for f in fields]].values[:,None,:]],axis=1)
 return b
def weight(a,extra=0):
 z=a.logZ_run.values+extra
 return np.exp(z-logsumexp(z))
def quant(x,w,probs=(.16,.5,.84)):
 j=np.argsort(x);v=w[j]
 return np.interp(probs,(np.cumsum(v)-.5*v)/v.sum(),np.asarray(x)[j])
def col(row,key,x,w,wide=False):
 for s,q in zip(([2,16,50,84,98] if wide else [16,50,84]),quant(x,w,[.025,.16,.5,.84,.975] if wide else [.16,.5,.84])):
  row[key+str(s)]=q
def summarize(h,k,group,a,diagnostics,extra=None):
 extra=np.zeros(len(a)) if extra is None else extra
 w=weight(a,extra);p=a.P.to_numpy();m=a.M1.values*a.q.values*1047.3486
 zs=np.asarray([r['logZ']+logsumexp(extra[a.seed==r['seed']])-np.log(r['n']) for r in diagnostics])
 lz=logsumexp(zs)-np.log(len(zs))
 row=dict(hip=h,model=k,group=group,n=len(a),runs=len(zs),logZ=lz,
          lnB_null=lz-diagnostics[0]['null'],logZ_sd=np.std(zs,ddof=1) if len(zs)>1 else np.nan,
          logZ_range=np.ptp(zs),IS_N=1/np.sum(w*w),p5_50=w@((p>=5)&(p<=50)),p_planet=w@(m<13),
          p_BD=w@((m>=13)&(m<80)),p_star=w@(m>=80))
 for key,v in [('P',p),('mass',m),('e',a.ecc),('i',np.degrees(np.arccos(a.cos_i))),
               ('a0',a.parallax*a.photocentre_au),('K',a.K*1000),('plx',a.parallax)]:
  col(row,key,np.asarray(v),w,key in ('P','mass'))
 if k in ('double','mixed'):
  col(row,'inner_P',a.inner_P.values,w);col(row,'inner_mass',a.q_in.values*a.M1.values*1047.3486,w)
  row['p_both_planet']=w@((m<13)&(a.q_in.values*a.M1.values*1047.3486<13))
 if h in centres:
  for j,c in enumerate(centres[h]):row['p_window'+str(j)]=w@(abs(np.log(p/c))<.08)
 return row
def get(folder,h,k):
 return pd.read_parquet(f'posterior/{h}_{folder}_{k}.parquet')
def skyweight(a,epoch=2022.116,sr=30,sp=3):
 if 'blend' in a and 'inner_P' in a:
  from mixed import position
  return position(orbit(a),a.M1.values,a.q.values,a.q_in.values,a.parallax.values,sr=sr,sp=sp)
 return imaging(orbit(a),a.M1.values,a.q.values,a.q_in.values,a.parallax.values,sr=sr,sp=sp)
def build(preview=False):
 Path('posterior').mkdir(exist_ok=True);out.mkdir(exist_ok=True)
 checks=[];allrows=[];fore=[];positions=[]
 for folder in ['chains','calibrated','extended','windows','freewin','imagefit','omit']:
  for h in TARGETS:
   for k in (['w0','w1'] if folder in ('windows','freewin') else (['single','stellar','twin','mixed'] if folder=='imagefit' else DIM)):
    a,diag=raw(folder,h,k)
    if a is None:continue
    checks.extend(diag);allrows.append(summarize(h,k,folder,a,diag))
    a.to_parquet(f'posterior/{h}_{folder}_{k}.parquet',index=False,compression='zstd',compression_level=6,use_dictionary=False,use_byte_stream_split=True)
    b=orbit(a)
    if h in [62350,70253] and folder in ('chains','windows') and k in ['single','double','twin','w0','w1']:
     for mode in ['free','sophie','jitter','cal']:
      upd=assess(h,b,mode)-a.ln_hist.values
      allrows.append(summarize(h,k,folder+'_'+mode,a,diag,upd))
    if h==70253 and folder in ('extended','calibrated','imagefit'):
     for width in [1,2]:
      add=skyweight(a,sr=30*width,sp=3*width)-a.get('ln_position',0)
      allrows.append(summarize(h,k,folder+'_image'+str(width),a,diag,add))
     co=weight(a,skyweight(a)-a.get('ln_position',0))
     for year in [2001.4958,2022.116,2027.116,2028.116,2029.116]:
      u,v=companion(b,a.M1.values,a.q.values,a.parallax.values,year,a.q_in.values)
      if k=='mixed':
       d,e=companion(b[:,1:],a.M1.values,a.q_in.values,a.parallax.values,year)
       eta=a.q_in.values/(1+a.q_in.values);u+=eta*d;v+=eta*e
      row=dict(group=folder,model=k,epoch=year)
      for name,x in [('east',u),('north',v),('rho',np.hypot(u,v)),('PA',np.degrees(np.arctan2(u,v))%360)]:
       col(row,name,x,co)
      positions.append(row)
    if h==62350 and folder in ('calibrated','windows') and k in ('single','double','w0','w1'):
     times=np.arange(0,49)/12+2027
     w=weight(a)
     base=velocity(b,np.array([2027.25-2017.5])).ravel()
     for t in times:
      pred=velocity(b,np.array([t-2017.5])).ravel()-base
      row=dict(model=k,epoch=t);col(row,'delta_ms',pred,w,True);fore.append(row)
 df=pd.DataFrame(allrows)
 df['dlogZ']=df.logZ-df.groupby(['hip','group']).logZ.transform('max')
 df.to_csv(out/'models.csv',index=False,float_format='%.8g')
 pd.DataFrame(checks).to_csv(out/'repeats.csv',index=False,float_format='%.9g')
 pd.DataFrame(fore).to_csv(out/'RV_predictions.csv',index=False,float_format='%.8g')
 pd.DataFrame(positions).to_csv(out/'conditional_positions.csv',index=False,float_format='%.8g')
 print(df[['hip','model','group','runs','logZ','dlogZ','logZ_sd','P16','P50','P84','mass16','mass50','mass84','p_planet','p_BD','IS_N']].round(2).to_string(index=False))
 if not preview:
  assert len(checks)==132 and df.runs.eq(3).all()
if __name__=='__main__':
 import sys
 build('--preview' in sys.argv)
