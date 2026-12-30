"""Conditional likelihood ratio from refits omitting whole B observing seasons.

Use full-data versus restricted-data *log odds differences*. An additive
constant depending only on the data (including the QR offset for spectra)
cancels. Absolute log predictive densities would require these constants.
Retrospective tests of the 23 published RVs can still share calibrations.
In the segment test no third-season spectrum trains the earlier templates.
"""
from robust_summary import *
import numpy as np
from scipy.special import logsumexp
laws='broad red earth annualGP quasi annred annual'.split()
subsets=[[x] for x in laws]+[laws,laws[1:6],['earth','annualGP','annual'],['broad','annual']]
def data(v):
    raw=stack('spectral/skyfit_'+v+'_*_grouped_*_*_0.csv')
    assert all(r['input']==v for r in raw)
    out={}
    for k in laws:
        rs=[r for r in raw if r['law']==k]
        by=group(rs,'rep')
        G=[]
        for idx in range(len(by)):
            a=sorted(by[str(idx),],key=lambda u:u['model'])
            if len(a)!=4:break
            assert [int(r['model']) for r in a]==list(range(4))
            G.append(a)
        if len(G)<2:continue
        out[k]={h:np.array([[float(r[h]) for r in a] for a in G]) for h in ('logz','focus','ess','error')}
    return out
def score(db,pp,q,rep=None):
    z=[];w=[];ed=[]
    for k in pp:
        u=db[k]['logz'];f=db[k]['focus']
        if rep is not None:u=u[[rep]];f=f[[rep]]
        t=u-np.log(len(u))
        if q==0.:t[:,1::2]=-np.inf
        elif q==1.:t[:,0::2]=-np.inf
        else:t+=np.log([1-q,q,1-q,q])
        z.append(logsumexp(t[:,:2]));w.append(logsumexp(t[:,2:]))
        ed.append(logsumexp(t[:,2:],b=f[:,2:]))
    L=logsumexp(w)-logsumexp(z)
    return L,np.exp(logsumexp(ed)-logsumexp(w))
def comparison():
    out=[]
    for v in ('pub','seg90','raw','rawseg90','segBT','rawsegBT','rawsegSpline'):
        for fold in (1,2,3):
            spline=v=='rawsegSpline'
            training=('rawsegSpNo' if spline else v+'hold')+str(fold)
            complete=('rawsegSpBlind'+str(fold) if spline else v)
            a=data(training)
            target=data(complete)
            if not target:continue
            for pp in subsets:
                if set(pp)-set(a) or set(pp)-set(target):continue
                nn=min(len(d[k]['logz']) for d in (a,target) for k in pp)
                count={'pub':(11,9,3),'seg90':(11,9,2)}['seg90' if 'seg' in v else 'pub'][fold-1]
                for q in (0.,.5,1.):
                    L,f=score(a,pp,q)
                    T,g=score(target,pp,q)
                    xy=[score(target,pp,q,i)[0]-score(a,pp,q,i)[0] for i in range(nn)]
                    e=min(d[k]['ess'].min() for d in (a,target) for k in pp)
                    mx=max(d[k]['error'].max() for d in (a,target) for k in pp)
                    bc=T-L
                    out.append(dict(data=v,omitted=fold,n_held=count,law='+'.join(pp),n_law=len(pp),priorA=q,reps=nn,
                       train_L=L,full_L=T,held_L=bc,held_factor=np.exp(bc),train_focus=f,full_focus=g,
                       lo=min(xy),hi=max(xy),span=np.ptp(xy),repeat_sign=int(min(xy)*max(xy)>0),
                       min_ess=e,max_nested_err=mx,training=training,test_included=complete))
    if out:summary('cd_seasons',out)
def posterior():
    tab=stack('spectral/lawpost_*.csv')
    if not tab:return
    mean=[];ref=read('results/cd_average.csv')
    for (v,k,h),g in sorted(group(tab,'data law host').items()):
        p,=[r for r in g if r['rep']=='-1']
        q=[r for r in g if r['rep']!='-1']
        assert abs(sum(float(p[x]) for x in ['focus','long','short'])-1.)<1.e-7
        if h=='mix':
            assert len(q)==int(p['n'])
            if '+' in k:
                s,=[r for r in ref if r['controls']==k and float(r['priorA'])==.5 and r['data']==v]
                assert abs(float(s['lnB'])-float(p['lnB']))<1.e-5,(k,v,p['lnB'],s['lnB'])
            join(p,q,'lnB focus Pb50 ms50 Kb50 alphaB50 within_5d',[min,max],['min','max'])
        mean.append(p)
    summary('cd_posterior',mean)
    summary('cd_period_density',stack('spectral/lawhist_*.csv'))
if __name__=='__main__':
    comparison()
    posterior()
