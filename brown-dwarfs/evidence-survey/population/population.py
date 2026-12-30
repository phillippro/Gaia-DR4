"""Target-level marginal likelihoods for a common, at-most-one satellite fraction."""
from files import *
from counts import keysets
from collections import defaultdict
from scipy.special import betaln,betainc,logsumexp
from scipy.optimize import brentq
import numpy as np
def posterior(ratios,prior=(1.,1.)):
    """Positive Bernstein expansion avoids cancellation near f=1."""
    b=np.asarray(list(ratios));n=len(b)
    assert np.all((b>0)&np.isfinite(b))
    a,c=prior
    z=np.array([1.])
    for x in b:z=np.convolve(z,[1.,x])
    k=np.arange(n+1)
    if np.all(z>0) and np.all(np.isfinite(z)):
        logz=np.log(z)
    else:
        # Use the logarithmic form for near-perfect sensitivity in all
        # targets, where the highest-order coefficient can underflow.
        logz=np.array([0.])
        for x in b:
            logz=np.logaddexp(np.r_[logz,-np.inf],np.r_[-np.inf,logz+np.log(x)])
    lw=logz+betaln(k+a,n-k+c)-betaln(a,c)
    den=logsumexp(lw)
    w=np.exp(lw-den)
    p=lambda f:w@betainc(k+a,n-k+c,f)
    quant=lambda target:brentq(lambda f:p(f)-target,0.,1.)
    def slope(f):return np.sum((b-1.)/(1.+(b-1.)*f))
    mode=0. if slope(0.)<=0 else 1. if slope(1.)>=0 else brentq(slope,0,1)
    def like(f):return math.prod(1.+(x-1.)*f for x in b)
    return dict(n=n,mean=w@((k+a)/(a+c+n)),median=quant(.5),upper90=quant(.90),upper95=quant(.95),
                p_below10=p(.1),p_below50=p(.5),mle=mode,integrated_vs_empty=math.exp(den),
                L50=like(.5),L100=like(1.))
def merge():
    base=read(O/'likelihood.csv')
    refined=read(O/'refined.csv')
    extra=read(O/'calibration.csv')
    repl={z['key']for z in refined}
    assert len(repl)==4
    group=defaultdict(list)
    for r in [*base,*refined,*extra]:
        t=r['model']
        if r['key']in repl and t=='nominal'and r['n']=='2048':continue
        group[t,int(r['low']),r['law'],r['key']].append(r)
    rows=[];sets=defaultdict(dict)
    for (m,lo,tag,k),g in sorted(group.items()):
        g=sorted(g,key=lambda v:int(v['rep']))
        assert [int(r['rep'])for r in g]==list(range(4)) and len({r['n']for r in g})==1
        bf=np.array([float(r['BF'])for r in g])
        weight=bf/bf.sum()
        peak=max(q*float(r['max_weight']) for r,q in zip(g,weight))
        ess=1./sum(q*q/float(r['ess'])for r,q in zip(g,weight))
        sets[m,lo,tag][k]=bf
        rows.append(dict(key=k,method=m,low=lo,law=tag,N=sum(int(r['n'])for r in g),
                    BF=bf.mean(),min_rep=min(bf),max_rep=max(bf),peak=peak,ESS=ess,
                    warning=int(peak>.05 or ess<100 or max(bf)/min(bf)>1.5)))
    save(O/'target_evidence.csv',rows)
    return sets
def combine(x,p):
    # Marginalize the stellar-planet state before mixing over satellite state.
    a,b,c=number(x,'A0','B0','AB_A')
    return ((1-p)*b+p*a*c)/(1-p+p*a)
def report():
    meta={r['key']:r for r in read(I/'sample.csv')}
    cohorts=keysets(meta)
    keys=cohorts['ref22']
    present=merge()
    joint=read(I/'double_track.csv')
    prior=defaultdict(dict)
    for r in joint:prior[r['law']][r['key']]=r
    summaries=[];influence=[];check=[]
    def push(kind,method,group,lo,law,prior_name,data,nwarn=0):
        assert len(data)==len(cohorts[group])
        a={'uniform':(1.,1.),'ends':(.5,.5),'low':(1.,4.)}[prior_name]
        x=posterior(data,a)
        summaries.append(dict(kind=kind,method=method,sample=group,low=lo,high=300,
                 law=law,prior=prior_name,flags=nwarn,**x))
        return x
    warn=defaultdict(set)
    for r in read(O/'target_evidence.csv'):
        if int(r['warning']):warn[r['method'],int(r['low']),r['law']].add(r['key'])
    for (m,lo,tag),values in sorted(present.items()):
        assert len(values)==22
        b={k:float(np.mean(x)) for k,x in values.items()}
        baseline=push('gaia_B',m,'ref22',lo,tag,'uniform',list(b.values()),len(warn[m,lo,tag]))
        if m=='nominal':
            for h in ['ends','low']:
                push('gaia_B',m,'ref22',lo,tag,h,b.values(),len(warn[m,lo,tag]))
            for group in ['first11','wide11']:
                push('gaia_B',m,group,lo,tag,'uniform',[b[k] for k in cohorts[group]],len(warn[m,lo,tag].intersection(cohorts[group])))
            for k in keys+['g210 j0719 lhs']:
                x=posterior(r for j,r in b.items()if j not in k.split())
                influence.append(dict(method=m,low=lo,law=tag,omit=k,all=baseline['upper95'],**x))
        replicas=[posterior(v[j]for v in values.values())['upper95']for j in range(4)]
        check.append(dict(method=m,low=lo,law=tag,pooled=baseline['upper95'],low_rep=min(replicas),high_rep=max(replicas),
                          **{f'rep_{j}':u for j,u in enumerate(replicas)}))
        if m=='nominal'and lo==100 and tag in prior:
            d=prior[tag]
            assert set(d)==set(cohorts['first11'])
            for p in (0.,.1,.5,1.):
                g={k:combine(r,p)for k,r in d.items()}
                if p==.5:assert max(abs(v-float(d[k]['mix']))for k,v in g.items())<1.e-7
                others=cohorts['wide11']
                nc=sum(int(r['flag'])for r in d.values())
                push('original_pair_model','pA_'+str(p),'first11',lo,tag,'uniform',g.values(),nc)
                push('one_fit_per_system','pA_'+str(p),'ref22',lo,tag,'uniform',
                    list(g.values())+[b[k]for k in others],nc+len(warn[m,lo,tag].intersection(others)))
    for p in (0.,.10,.5,1.):
        push('survey_broad','pA_'+str(p),'ref22',10,'broad','uniform',[combine(meta[k],p)for k in keys])
    save(O/'population.csv',summaries)
    save(O/'omit.csv',influence)
    save(O/'integration.csv',check)
    print(len(summaries),'prior and likelihood combinations,',len(influence),'omission tests')
    for r in summaries:
        if r['prior']=='uniform' and r['sample']=='ref22'and r['method']in ('nominal','pA_0.5'):
            print(r['kind'],r['low'],r['law'],round(r['upper95'],3),round(r['L100'],4))
if __name__=='__main__':report()
