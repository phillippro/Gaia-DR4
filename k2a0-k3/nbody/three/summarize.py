from fit import *
import pandas as pd
from pull import ids
from pathlib import Path
def qt(x,w):
 idx=np.argsort(x);return np.interp([.16,.5,.84],np.cumsum(w[idx])/sum(w),x[idx])
def table():
 runs=[];stats=[];zout=[]
 for i,sid in enumerate(ids.split(',')):
  for k in [3,22,31]:
   data=[];weights=[];logs=[];nc=[];ns=[];axs=[]
   for s in [11,22,33]:
    f=f'{i}_{k}_{s}'
    if not Path('w'+f).exists():continue
    d=np.load('b'+f+'.npz');V=d['values'];n=3 if k==3 else 4
    dl,sp,w=np.loadtxt('w'+f).T
    a=d['trace'][-1,1];z=a+logsumexp(dl+sp)-np.log(len(w));logs.append(z)
    M=Model(i,k);M.h/=2
    Y=M.y.copy();M.y=np.loadtxt('al%d'%i)[:,2]
    # remove mean correction, retain calibration uncertainty
    dx=np.array([M.like(x) for x in d['X']])-d['L']+sp
    nc.append(a+logsumexp(dx)-np.log(len(w)));ns.append(a+logsumexp(dl)-np.log(len(w)))
    runs.append([sid,k,s,a,z,nc[-1],ns[-1],1/(w@w),np.median(abs(dl)),np.max(d['L']),np.mean(d['trace'][:,3])])
    data.append(V);weights.append(w)
   if not logs:continue
   V=np.vstack(data);W=np.hstack(weights)/len(weights)
   names=['mass'+h for h in 'ABCD'[:n]]+['flux'+h for h in 'ABCD'[:n]]+['parallax','Ag','jitterAL','jitterRV','rmsALprojected','rmsRV','chiSED']
   for j in (['outer','middle'] if k==3 else ['outer','middle','short'] if k==22 else ['outer','short','middle']):names+=[j+'_'+h for h in ['P','e','M','inc','omega','longitude']]
   if k!=3:
    l,r=(2,3) if k==22 else (0,1)
    ma=V[:,l]+V[:,r];p=V[:,names.index('short_P')]
    amp=V[:,8]*(ma*(p/365.25)**2)**(1/3)*abs(V[:,n+l]*V[:,r]-V[:,n+r]*V[:,l])/ma
    V=np.c_[V,amp];names+=['short_alpha_mas']
   for h,x in zip(names,V.T):stats.append([sid,k,h,*qt(x,W)])
   zout.append([sid,k,len(logs),np.median(logs),min(logs),max(logs),np.median(nc),np.median(ns),np.median(logs)-np.median(base) if k!=3 else 0])
   if k==3:base=logs
 pd.DataFrame(runs,columns='source_id model seed logZ_base logZ logZ_zero_cal_mean logZ_no_shape ESS_reweight median_abs_step_change best_logL accept'.split()).to_csv('runs.csv',index=False)
 pd.DataFrame(stats,columns='source_id model parameter q16 q50 q84'.split()).to_csv('posterior.csv',index=False)
 pd.DataFrame(zout,columns='source_id model repeats logZ min max zero_mean no_shape delta'.split()).to_csv('evidence.csv',index=False)
if __name__=='__main__':table()
