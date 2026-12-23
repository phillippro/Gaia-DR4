"""Validate Hipparcos-2 IAD. Implement the observation-realignment search from Brandt et al. 2021 with cumulative sufficient statistics."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np, pandas as pd, csv, ast, time
import re
def get_map():
 m={}
 with open('htof.csv') as fp:
  for row in list(csv.reader(fp,quotechar="'"))[1:]:m[int(row[0])]=ast.literal_eval(row[2])
 return m
def basis(t,s,c,pf,k,bias=.81,jerk=1.69):
 x=np.column_stack([s,c,pf,t*s,t*c])
 if k>=7:x=np.column_stack([x,.5*(t*t-bias)[:,None]*x[:,:2]])
 if k==9:x=np.column_stack([x,(t*t*t-jerk*t)[:,None]*x[:,:2]/6])
 return x
def align(a,h,rejs):
 n=len(a);k=int(h.extra);m=n-k
 if not k:return np.arange(n)
 if k>4:
  if h.hip not in rejs:return None
  return np.delete(np.arange(n),rejs[h.hip])
 # For each topology compare gradient against zero, ignoring marked nonpositive weights
 io,t,p,s,c,y,sig=a.T
 X=basis(t,s,c,p,5)
 v=np.where(sig[:m]>0,y[:m]/np.maximum(.0001,sig[:m])**2,0.)
 sums=[np.vstack([np.zeros(5),np.cumsum(X[j:j+m]*v[:,None],axis=0)]) for j in range(k+1)]
 diff=[sums[j]-sums[j+1] for j in range(k)]
 ans=np.inf;ids=None
 if k==1:
  ids=[np.argmin(np.sum((sums[-1][-1]+diff[0])**2,axis=1))]
 else:
  # 2 or 3 missing rows allow all original rows. For four, removing the last row of an orbit also allows repeated removals.
  def top(j,lo,net,rows):
   nonlocal ans,ids
   if j==k-1:
    g=net+diff[j][lo:];loss=np.einsum('ij,ij->i',g,g)
    b=np.argmin(loss)
    if loss[b]<ans:ans=loss[b];ids=rows+[int(b+lo+j)]
   else:
    for v in range(lo,m+1):top(j+1,v,net+diff[j][v],rows+[v+j])
  if k<4:top(0,0,sums[-1][-1],[])
  else:
   import itertools
   orbits,end,norb=np.unique(io,return_index=True,return_counts=True)
   o=end+norb-1
   # One representative per multiplicity; absolute time indices always increase.
   combos=np.array(list(itertools.combinations_with_replacement(range(len(o)),k)),dtype=int)
   z=o[combos].copy()
   for col in range(k-2,-1,-1):z[:,col]=np.minimum(z[:,col],z[:,col+1]-1)
   z=z[(z>=end[combos]).all(axis=1)]
   cost=sums[-1][-1]+sum(diff[j][z[:,j]-j] for j in range(k))
   ids=z[np.argmin(np.einsum('ij,ij->i',cost,cost))]
 return np.delete(np.arange(n),ids)
def solution(a,h,ids):
 m=h.nob;k=max(5,int(h.isol_n)%10)
 io,t,pf,s,c=a[ids,:5].T
 res,sig=a[:m,5:7].T
 ix=sig>0
 rowid=ids[ix];oldid=np.arange(m)[ix]
 io,t,pf,s,c,res,sig=map(lambda x:x[ix],(io,t,pf,s,c,res,sig))
 X=basis(t,s,c,pf,k)
 nu=len(t)-k
 infl=(np.sqrt(2/(9*nu))*h.f2+1-2/(9*nu))**1.5
 A=X/sig[:,None];u=res/sig
 off=np.linalg.lstsq(A,u,rcond=None)[0]
 stderr=np.sqrt(np.diag(np.linalg.inv(A.T@A)))*infl
 referr=np.array([h.e_ra,h.e_dec,h.e_plx,h.e_pmra,h.e_pmdec,h.e_dpmra,h.e_dpmdec,h.e_ddpmra,h.e_ddpmdec])[:k]
 grad=np.linalg.norm(A.T@u)*2
 diffmax=np.max(np.abs(off[:5]));ediff=np.max(np.abs(stderr[:5]-referr[:5]))
 y=res+X@np.array([0,0,h.plx,h.pmra,h.pmdec,h.dpmra,h.dpmdec,h.ddpmra,h.ddpmdec])[:k]
 assert np.isfinite(y).all()
 data=np.column_stack([np.full(len(t),h.hip),rowid,oldid,io,t,pf,s,c,res,sig,infl*sig,y])
 diag=dict(hip=h.hip,method='java_'+('as_is' if h.extra==0 else 'partial' if h.extra<=4 else 'htof'),offmax=diffmax,errmax=ediff,errmax_all=np.max(abs(stderr-referr)),grad=grad,infl=infl,n_ok=len(t),removed=' '.join(map(str,np.setdiff1d(np.arange(h.nres),ids))),nr_ok=(h.nr==h.nnegative_nob))
 return data,diag
def run():
 hdr=pd.read_csv('headers.csv').sort_values('hip')
 raw=pd.read_parquet('raw.parquet')
 w=raw[['iorb','t','pf','s','c','res','sres']].values
 assert np.all(np.repeat(hdr.hip,hdr.nres).to_numpy()==raw.hip)
 rejs=get_map()
 rec=[];d=[];offset=0
 for h in hdr.itertuples():
  a=w[offset:offset+h.nres];offset+=h.nres
  ids=align(a,h,rejs) if h.isol_n%10!=3 else None
  if ids is None:continue
  scans,diag=solution(a,h,ids)
  rec.append(scans);d.append(diag)
 v=pd.DataFrame(np.vstack(rec),columns='hip row_geo row_res iorb t pf s c res sres sig y'.split())
 for c in ['hip','iorb','row_geo','row_res']:v[c]=v[c].astype('int32')
 v.to_parquet('java.parquet',index=False,compression='zstd')
 s=hdr.merge(pd.DataFrame(d),on='hip',how='left')
 s['java_ok']=(s.offmax<.12)&(s.errmax<.04)&(s.nr==s.nnegative_nob)
 s.to_csv('java_ref.csv',index=False)
 print(s.groupby('method')[['java_ok','offmax','grad','errmax','n_ok']].agg(['sum','size','max','median']).to_string(),flush=True)
 print(s[~s.java_ok | (s.isol_n==9)][['hip','isol_n','extra','nob','offmax','errmax','errmax_all','f2','nr','nnegative_nob','grad','java_ok']].to_string(index=False),flush=True)
if __name__=='__main__':run()
