"""Publish the fitted orbital particles, evidence diagnostics and predictive summaries."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import logsumexp
from fit import plan,centres,extra
from posterior import fields,orbit,quant,weight,col
from extra import velocity

def sample(d,k):
 return pd.read_parquet(f'posterior/{d}_{k}.parquet')

def build():
 Path('posterior').mkdir(exist_ok=True);Path('tables').mkdir(exist_ok=True)
 diagnostics=[];results=[];fore=[]
 for d,k in plan:
  aa=[];ls=[];ns=[]
  for rep in range(4):
   z=np.load(f'raw/{d}_{k}_{rep}.npz');t=z['trace'];b=z['orbit']
   assert t[-1,0]==1 and np.isfinite(t).all()
   ll=t[-1,1];ls.append(ll);ns.append(float(z['null']))
   a=pd.DataFrame(b[:,0,:],columns=fields)
   if b.shape[1]==2:
    for j,key in enumerate(fields):a['inner_'+key]=b[:,1,j]
   a['seed']=int(z['seed']);a['rep']=rep;a['logZ_run']=ll;a['M1']=z['M1'];a['q']=z['q'];a['q_in']=z['inner']
   for j,key in enumerate(['ln_al','ln_rv','parallax','chi_al','chi_rv','eparallax']):a[key]=z['like'][:,j]
   a['ln_S']=extra(b) if d=='noE' else 0.
   if d!='noE':
    assert a.ln_rv.eq(0).all() and a.ln_S.eq(0).all()
   diagnostics.append(dict(data=d,model=k,rep=rep,seed=int(z['seed']),n=len(a),lnZ=ll,ln_null=ns[-1],levels=len(t),
       accept=t[-1,2],families=t[-1,3],max_lnL=t[-1,4],P50=a.P.median(),mass50=(a.M1*a.q*1047.3486).median()))
   aa.append(a)
  a=pd.concat(aa,ignore_index=True)
  a.to_parquet(f'posterior/{d}_{k}.parquet',index=False,compression='zstd',compression_level=6,use_dictionary=False,use_byte_stream_split=True)
  w=weight(a)
  p=a.P.values;m=(a.M1*a.q).values*1047.3486
  lz=logsumexp(ls)-np.log(len(ls))
  row=dict(data=d,model=k,lnZ=lz,lnB_null=lz-ns[0],lnZ_sd=np.std(ls,ddof=1),lnZ_range=np.ptp(ls),n=len(a),
      w7=w@(abs(np.log(p/centres['w7']))<.08),w5=w@(abs(np.log(p/centres['w5']))<.08),
      p_lt13=w@(m<13),p_lt80=w@(m<80),p_5_50=w@((p>=5)&(p<=50)))
  for key,x in [('P',p),('mass',m),('e',a.ecc),('i',np.degrees(np.arccos(a.cos_i))),('a0',a.photocentre_au*a.parallax),
                ('K',1000*a.K),('q',a.q),('a_AU',np.cbrt(p**2*a.M1*(1+a.q+a.q_in)))]:
   col(row,key,np.asarray(x),w,key in ('P','mass'))
  if k=='double':
   col(row,'innerP',a.inner_P.values,w);col(row,'innerM',a.q_in.values*a.M1.values*1047.3486,w)
   row['p_either_65_90']=w@(a.P.between(6.5,9)|a.inner_P.between(6.5,9)).values
   row['p_both_gt1']=w@((m>1)&(a.q_in.values*a.M1.values*1047.3486>1))
  results.append(row)
  if k in ('w7','w5','single','double','free') and d!='zero':
   tt=np.arange(25)/12+2027.0
   v=velocity(orbit(a),tt-2017.5)
   v-=v[:,[0]]
   for j,epoch in enumerate(tt):
    dv=v[:,j];ww=w
    if d=='sky':
     if k=='double':
      vi=velocity(orbit(a)[:,1:],np.array([tt[0],epoch])-2017.5)
      u=dv-2*(vi[:,1]-vi[:,0]);dv=np.r_[dv,-dv,u,-u];ww=np.tile(w/4,4)
     else:dv=np.r_[dv,-dv];ww=np.tile(w/2,2)
    r=dict(data=d,model=k,epoch=epoch)
    col(r,'dv',dv,ww,True);col(r,'abs_dv',np.abs(dv),ww)
    fore.append(r)
 for name,rows in [('fits',results),('runs',diagnostics),('forecast',fore)]:
  pd.DataFrame(rows).to_csv(f'tables/{name}.csv',index=False,float_format='%.9g')
 print(pd.DataFrame(results)[['data','model','lnZ','lnB_null','lnZ_sd','P16','P50','P84','mass16','mass50','mass84','p_lt13','w7','w5']].round(3).to_string(index=False))
if __name__=='__main__':build()
