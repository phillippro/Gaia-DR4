"""Exact weighted posterior summaries for the correlated RV trials on CD-35 2722.

For a specified extraction only. Mix independent estimates of the integral,
then average over A absent/present, then optionally over covariance laws.
Also keep the within-replicate results to diagnose mode loss. A weak
Bayes factor can coexist with a concentrated conditional period.
"""
import csv,sys,itertools
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from scipy.ndimage import gaussian_filter1d
D=Path(__file__).resolve().parent
F=D.parent/'outputs/cd_joint'
names='broad red earth annualGP quasi annred annual'.split()
params='Pb eb Kb ms alphaB frac ciB mb Jb Ja floorA floorB sigma1 sigma2 corrA corrB'.split()
def quantile(x,w):
    s=x.argsort();p=w[s]
    return np.interp([.05,.16,.5,.84,.95],(np.cumsum(p)-.5*p)/p.sum(),x[s])
def load(v,k,n):
    Z=[];db=[]
    for r in range(n):
        a=[]
        for j in range(4):
            p='skyfit_%s_%s_grouped_%d_%d_0'%(v,k,j,r)
            with (D/(p+'.csv')).open() as f:t,=csv.DictReader(f)
            a.append(float(t['logz']))
            if j<2:continue
            with np.load(F/(p+'.npz')) as f:
                assert abs(float(f['logz'])-a[-1])<1.e-7
                labels=list(f['fields'])
                y=f['y'][:,[labels.index(z) for z in params]]
                w=f['w']
                assert np.isclose(w.sum(),1.) and np.isfinite(y).all()
                assert np.min(y[:,0])>=10 and np.max(y[:,0])<=800.
                assert abs(w@((y[:,0]>150)&(y[:,0]<200))-float(t['focus']))<1.e-6
                db.append((k,r,j,y,w))
        Z.append(a)
    return np.array(Z),db
def summarize(v,subset,cache,n,out,dist):
    t='+'.join(subset)
    a=np.stack([cache[k][0] for k in subset])
    assert a.shape==(len(subset),n,4)
    db=[entry for k in subset for entry in cache[k][1]]
    P=np.geomspace(10,800,769)
    for r in [-1]+list(range(n)):
        z=a if r<0 else a[:,[r],:]
        for host in ('mix','M2','M3') if r<0 and len(subset)==1 else ('mix',):
            models={'mix':[2,3],'M2':[2],'M3':[3]}[host]
            norm=logsumexp(z[:,:,models])
            lnB=norm-logsumexp(z[:,:,[j-2 for j in models]])
            sel=[(y,w*np.exp(a[subset.index(k),rep,j]-norm)) for k,rep,j,y,w in db if (r<0 or r==rep) and j in models]
            y=np.concatenate([q[0] for q in sel]);w=np.concatenate([q[1] for q in sel])
            assert abs(w.sum()-1.)<1.e-9
            u=dict(data=v,law=t,n=n,host=host,rep=r,lnB=lnB,ESS=1./(w@w),max_weight=max(w))
            p=y[:,0]
            h=np.histogram(p,bins=P,weights=w)[0]
            assert np.isclose(h.sum(),1.)
            # Fixed 1.5% bandwidth in natural log period. No new search threshold.
            d=gaussian_filter1d(h,.015/np.log(P[1]/P[0]))
            u['peak_logP_days']=np.sqrt(P[d.argmax()]*P[d.argmax()+1])
            u['half_cycle']=w@(np.abs(p-365.25/2)<3.)
            u['within_5d']=w@(np.abs(p-171.11)<5.)
            u['within_10pc']=w@(np.abs(p/171.11-1.)<.1)
            u['focus']=w@((p>150)&(p<200))
            u['long']=w@(p>200.)
            u['short']=w@(p<150.)
            u['alias110']=w@((p>104)&(p<123))
            u['alias320']=w@((p>270)&(p<380))
            u['small']=w@(y[:,params.index('ms')]<1.)
            u['sigma1_gt1']=w@(y[:,params.index('sigma1')]>1.)
            u['sigma2_gt1']=w@(y[:,params.index('sigma2')]>1.)
            u['sigma1_larger']=w@(y[:,params.index('sigma1')]>y[:,params.index('sigma2')])
            u['window_ess']=u['focus']**2/np.sum((w*((p>150)&(p<200)))**2)
            for i,k in enumerate(params):
                if r>=0 and k not in ('Pb','ms','alphaB','Kb'):continue
                for mask,prefix in [(np.ones(len(p),bool),''),((p>150)&(p<200),'focus_')]:
                    if prefix and i>=8:continue
                    for hq,val in zip(('05','16','50','84','95'),quantile(y[mask,i],w[mask])):
                        u[prefix+k+hq]=val
            out.append(u)
            if r==-1 and host=='mix':
                for x,x1,f,g in zip(P,P[1:],h,d):dist.append(dict(data=v,law=t,lo=x,hi=x1,prob=f,smoothed=g))
    print(v,t,out[-n-1]['lnB'],len(out),flush=True)
def write(n,arr):
    fields=list(dict.fromkeys(k for r in arr for k in r))
    with (D/(n+'.csv')).open('w') as h:
        w=csv.DictWriter(h,fields,lineterminator='\n');w.writeheader();w.writerows(arr)
def go(v,n):
    out=[];dist=[];c={}
    for k in names:c[k]=load(v,k,n)
    for subset in [[x] for x in names]+[names,names[1:6],['earth','annualGP','annual'],['broad','annual']]:
        summarize(v,subset,c,n,out,dist)
    write('lawpost_'+v,out);write('lawhist_'+v,dist)
if __name__=='__main__':go(sys.argv[1],int(sys.argv[2]))
