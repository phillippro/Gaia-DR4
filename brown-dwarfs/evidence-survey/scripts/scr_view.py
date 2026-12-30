"""Report evidence comparisons for SCR under identical scan and RV selections.

For each bridge use the same latent Gaussian coordinates on both sides.
For the common host mix use B/0, AB/A and A/0, with AB/B as a closure
diagnostic. Show all repeat ranges and the independent nested comparison.
The named fixed track comes from a search of the data.
"""
from robust_summary import *
import numpy as np
def avg(a):return lse(a)-log(len(a))
def modelmean(x,y,odds):
    return lse([x,y+odds])-lse([0.,odds])
def mixture(a,b,c):
    return modelmean(b,c-a,a)
def fitset():
    t=stack('resolved/fit_*_[0-3]_[0-9].csv')
    m=[];rows=[];nl=[];params=[];stats=[]
    for key,g in group(t,'case j').items():
        case,j=key
        if len(g)<2:continue
        assert len(g)==len(set(x['rep'] for x in g))
        r=dict(case=case,model=j,n=len(g),lnZ=avg(floats(g,'logz')),min_ess=min(floats(g,'ess')),maxerr=max(floats(g,'error')))
        for tag in ['n_A','n_B','images','nrv']:r[tag]=g[0][tag]
        join(r,g,'logz max_ll B_peak72 B_peak149 B_above1 B_above5 A_peak72 A_peak149 A_above1 A_above5 sB50 sA50')
        m.append(r)
        for tag in ('Pwide','ewide','q','sA','sB','pi','MA','MB','PA','mA','aA','KA','eA','fracA','PB','mB','aB','KB','eB','fracB','signal','center','jitter'):
            if tag+'50' not in g[0]:continue
            q=dict(case=case,model=j,parameter=tag,n=len(g))
            for i in ('05','16','50','84','95'):q['q'+i]=median(floats(g,tag+i))
            q.update(mid_min=min(floats(g,tag+'50')),mid_max=max(floats(g,tag+'50')))
            params.append(q)
    for (case,rep),g in sorted(group(t,'case rep').items()):
        if len(g)!=4:continue
        v={int(k['j']):float(k['logz']) for k in g}
        assert len(v)==4
        a,b,c=[v[i]-v[0] for i in (1,2,3)]
        r=dict(case=case,rep=rep,lnB0=b,lnA0=a,lnAB_A=c-a,lnAB_B=c-b,lnAB0=c,lnBA=b-a,lnMix=mixture(a,b,c))
        nl.append(r)
    b=stack('resolved/bridge_*_[0-9].csv')
    for (case,rep),g in sorted(group(b,'case rep').items()):
        e={(r['small'],r['large']):float(r['bridge']) for r in g}
        assert len(e)==4
        x,y,z,w=[e[k] for k in [('0','2'),('1','3'),('0','1'),('2','3')]]
        dr=x+w-z-y
        rows.append(dict(case=case,rep=rep,lnB0=x,lnAB_A=y,lnA0=z,lnAB_B=w,lnAB0=z+y,lnBA=x-z,
          lnMix=modelmean(x,y,z),closure=dr,minov=min(floats(g,'overlap')),maxsplit=max(floats(g,'half'))))
    for (case,),g in sorted(group(m,'case').items()):
        a=[r for r in nl if r['case']==case];j=[r for r in rows if r['case']==case]
        if len(g)!=4 or len(a)<2:continue
        f={int(x['model']):x for x in g}
        if any(int(x['n'])!=len(a) for x in g):continue
        key='lnB0 lnA0 lnAB_A lnAB_B lnAB0 lnBA lnMix'
        u=dict(case=case,**{x:f[0][x] for x in ('n_A','n_B','images','nrv','n')})
        for kind,h in [('nested',a),('bridge',j)]:
            if len(h)<2:continue
            r=dict(**u,method=kind,runs=len(h));join(r,h,key)
            if kind=='nested':
                z=[f[n]['lnZ'] for n in range(4)];p,q,s=[t-z[0] for t in z[1:]]
                for k,number in zip(key.split(),[q,p,s-p,s-q,s,q-p,mixture(p,q,s)]):r[k]=number
            else:
                for k in key.split():r[k]=r[k+'_mid']
                r.update(closure=max(abs(x) for x in floats(j,'closure')),min_overlap=min(floats(j,'minov')),
                         split_max=max(floats(j,'maxsplit')))
                r.update(flagged=int(r['closure']>.25 or r['min_overlap']<.05 or r['split_max']>.15 or
                            max(r[k+'_hi']-r[k+'_lo'] for k in ('lnB0','lnAB_A','lnMix'))>.45 or len(h)<3))
            for k in key.split():r['BF_'+k[2:]]=exp(r[k])
            r['P72_B']=f[2].get('B_peak72_mid');r['P149_B']=f[2].get('B_peak149_mid')
            stats.append(r)
    summary('scr_fits',m);summary('scr_parameters',params);summary('scr_runs',[dict(r,method='nested') for r in nl]+[dict(r,method='bridge') for r in rows])
    summary('scr_odds',stats)
def locked():
    tab=stack('resolved/locked_[0-9][0-9].csv')
    prs=[];grows=[]
    for (case,),g in sorted(group(tab,'case').items()):
        part=group(g,'rep')
        sets=[]
        for (rep,),a in part.items():
            if len(a)!=3:continue
            k=sorted(a,key=lambda x:int(x['model']));z=floats(k,'logz')
            sets.extend(k)
            prs.append(dict(case=case,rep=rep,lnBA=z[2]-z[1],lnB0=z[2]-z[0],lnA0=z[1]-z[0]))
        if len(sets)<6:continue
        f=group(sets,'model')
        x,b,c=[avg(floats(f[str(j),],'logz')) for j in (0,1,2)]
        r=dict(case=case,n=len(sets)//3,period=g[0]['period'],alpha=g[0]['alpha'],ci=g[0]['ci'],
               lnBA=c-b,lnB0=c-x,lnA0=b-x,miness=min(floats(sets,'ess')),max_error=max(floats(sets,'error')))
        join(r,[k for k in prs if k['case']==case],'lnBA lnB0 lnA0')
        for col in 'lnBA lnB0 lnA0'.split():
            r['log10BF_'+col[2:]]=r[col]/np.log(10.)
            r['BF_'+col[2:]]=exp(r[col]) if abs(r[col])<700 else ''
        for b,lab in [('0','null'),('1','A'),('2','B')]:
            for k in ('MA50','MB50','ma50','mb50','p_above13','p_above10pct','K50','sA50','sB50','chi50'):
                r[lab+'_'+k]=median(floats(f[b,],k))
        grows.append(r)
    summary('scr_matched_runs',prs);summary('scr_matched',grows)
if __name__=='__main__':fitset();locked()

def subpair():
    rows=[]
    for (case,band),g in sorted(group(stack('resolved/sub_*_*.csv'),'case range').items()):
        assert len(set(r['rep'] for r in g))==len(g)
        a=floats(g,'bar')
        z=dict(case=case,window=band,n=len(g),lnB0=median(a),BF=exp(median(a)),nested=avg(floats(g,'ln'))-avg(floats(g,'ln0')),
               minESS=min(floats(g,'ess')),min_overlap=min(floats(g,'overlap')),split_max=max(floats(g,'split')))
        join(z,g,'bar near sub13 focus')
        for p in ['PB','mB','MB','frac','alpha','K','JB']:
            for s in ('05','16','50','84','95'):
                z[p+s]=median(floats(g,p+s))
        rows.append(z)
    if rows:summary('scr_subpair',rows)
if __name__=='__main__':subpair()
