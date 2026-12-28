"""Occurrence inference from detected-state tables, using broad-support quadrature."""
from pathlib import Path
import os
for key in ('VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np,pandas as pd
from scipy.stats import qmc
from scipy.special import logsumexp,logit
root=Path('four/results')
arms=['G','HG','GR','HGR']
def read(file):return pd.read_csv(root/file,dtype={'name':str})
def mat(d,kind='c',smooth=.5):
    m=d[[f'{kind}{i}{j}' for i in range(4) for j in range(4)]].to_numpy(float).reshape(len(d),4,4)
    assert (m.sum(axis=2)>0).all()
    if kind=='c':
        for i in range(4):
            for j in range(4):
                if (i&j)==j:m[:,i,j]+=smooth
                else:assert not m[:,i,j].any()
    return m/m.sum(axis=2,keepdims=True)
def quant(x,w):
    s=np.argsort(x);u=w[s]
    return np.interp([.025,.16,.5,.84,.975],u.cumsum()-.5*u,x[s])
def run(d,mode,classification='y',order=16,seed=731):
    z=d[[classification+str(i) for i in range(4)]].to_numpy()
    np.testing.assert_allclose(z.sum(axis=1),1)
    C=mat(d,smooth=0 if classification=='se' else .5)
    u,v,p=qmc.Sobol(3,seed=seed,scramble=True).random_base2(order).T
    b=u**2.15;q=v**1.65
    base=1.15*np.log(u)+.65*np.log(v)
    theta=np.c_[(1-b)*(1-q),(1-b)*q,b*(1-p),b*p]
    uncertain=np.flatnonzero(z.max(axis=1)<1-1e-10)
    fixed=np.setdiff1d(np.arange(len(d)),uncertain)
    cat=C[fixed,:,z[fixed].argmax(axis=1)]
    for i in range(0,len(fixed),32):
        base+=np.log(np.maximum(1e-200,theta@cat[i:i+32].T)).sum(axis=1)
    im=qmc.Sobol(max(1,len(uncertain)),seed=seed+175,scramble=True).random_base2(8)[:,:len(uncertain)]
    paths,counts=np.unique((im[:,:,None]>z[uncertain].cumsum(axis=1)).sum(axis=2),axis=0,return_counts=True)
    if not len(uncertain):paths=np.zeros((1,0),int);counts=np.array([256])
    ll=np.zeros((len(theta),len(counts)))
    for j,i in enumerate(uncertain):ll+=np.log(np.maximum(theta@C[i],1e-200))[:,paths[:,j]]
    ll+=base[:,None]
    records=[]
    for prior,extra in [('flat',np.zeros(len(theta))),('centered',-.5*(logit(p)-logit(q))**2-np.log(p*(1-p)))]:
        lp=ll+extra[:,None]
        w=np.exp(lp-logsumexp(lp,axis=0))@(counts/256.)
        w/=w.sum()
        rec=dict(case=mode,arm=d.arm.iloc[0],classification=classification,prior=prior,N=len(z),
             Aonly=z[:,1].sum(),Bonly=z[:,2].sum(),AB=z[:,3].sum(),ess=1/(w@w),
             Pr_plus=w@(p>q),Pr_gap_lt10=w@(p>.9),Pr_gap_lt05=w@(p>.95))
        for k,x in dict(R=p/q,p=p,q=q,b=b,gap=1-p).items():
            for a,t in zip(['025','16','50','84','975'],quant(x,w)):rec[k+a]=t
        records.append(rec)
    return records
def main():
    rate=[];d=read('response.csv.gz')
    for (case,arm),g in d.groupby(['case','arm'],sort=False):
        rate.extend(run(g,case,order=18 if case in ['main','exact'] else 15))
        if case in ['main','exact']:
            rate.extend(run(g,case,'ext',order=18))
            rate.extend(run(g,case+'repeat',order=17,seed=98314))
        print(case,arm,round(rate[-2]['R50'],2),flush=True)
    df=pd.DataFrame(rate)
    df.to_csv(root/'rates.csv',index=False)
    print(df[(df['case']=='main')][['arm','classification','prior','Aonly','Bonly','AB','ess','R025','R50','R975','Pr_plus','p50','q50','gap50']].round(4).to_string(index=False))
if __name__=='__main__':main()
