"""Forced identification versus detection at fixed relative displacement.

Summaries of rates are draw weighted. Summaries of percentiles refer to
medians of the independent estimates, not percentiles of a pooled sample.
"""
from bright_view import *
import numpy as np
MODES=('primary','sky','rv','joint')
STATS='SB SA SR SG K mA alpha logB'.split()
PROB='known sign oracle correctB secureB correctA wrongB force0 force100 false100 true100 identified guard both'.split()
def calc(g,k):
    w=[float(r['n'])for r in g]
    z=floats(g,k)
    assert len(w)==len(z)
    return sum(x*y for x,y in zip(w,z))/sum(w)
def method(folder,baseline,reps):
    data=stack(prefix+folder+'/*.csv')
    assert data
    plans=set((r['key'],r['rv'],r['frame'])for r in data)
    assert len(plans)==11
    assert len({r['seed']for r in data})==len(plans)*reps
    for pn,g in labels(data,'seed'):
        orig=[z for z in g if z['sample']=='all']
        assert len(orig)==96 and len({(x['mass'],x['band'],x['mode'])for x in orig})==96
        for tag,h in labels(g,'mass band sample'):
            assert len(h)==4
            by={r['mode']:r for r in h};assert set(by)==set(MODES)
            n=int(by['joint']['n']);assert all(int(z['n'])==n for z in h)
            if tag['sample']=='all':assert n==2048
            else:assert all(abs(float(z['both'])-1.)<1.e-9 for z in h)
            for x in h:
                assert 0.<=float(x['sign'])<=float(x['known'])+1.e-9
                assert float(x['true100'])<=float(x['secureB']) and float(x['false100'])<=float(x['force100'])
                if x['mode']in ('primary','rv'):
                    assert abs(float(x['known'])-.01)<1.e-8 and float(x['true100'])==0.
            assert float(by['joint']['known'])>=float(by['sky']['known'])-1.e-7
    tags=names()
    rows=[];compact=[]
    for label,g in labels(data,'key rv frame sample mode lo hi mass'):
        k=label['key'];a=tags[k]
        assert len(set(z['rep']for z in g))==len(g)
        if label['sample']=='all':assert len(g)==reps
        q=dict(**label,baseline=int(baseline),A=a['label_A'],B=a['name'],anchors=len(g),
               n=int(sum(floats(g,'n'))),q=g[0]['q'],retained=sum(floats(g,'n'))/(2048*reps))
        for s in 'nA nB hip nrv MB'.split():
            assert len(set(r[s]for r in g))==1
            q[s]=g[0][s]
        join(q,g,'star inner plx ja jb rank_joint rank_sky rank_rv')
        for k,b in [('qr',2.e-5),('jac',2.e-5),('gls',1.e-7),('parity',1.e-7),('vel',1.e-4)]:
            q[k]=max(floats(g,k));assert q[k]<b
        for p in PROB:
            q[p]=calc(g,p)
            assert 0.<=q[p]<=1.+1.e-9
            q[p+'_sd']=rms(g,p)
        for p in ['known','correctB','force100','true100']:
            q[p+'_lo']=min(floats(g,p));q[p+'_hi']=max(floats(g,p))
        for p in STATS:
            for suffix in ['05','50','95']:
                q[p+suffix]=median(floats(g,p+suffix))
        q['small']=int(len(g)<4 or q['n']<800)
        rows.append(q)
    for label,g in labels(rows,'key rv frame sample lo hi mass'):
        assert len(g)==4
        items={z['mode']:z for z in g}
        z=items['joint']
        q=dict(**label,baseline=int(baseline))
        for k in 'A B MB q anchors n nA nB hip nrv retained small ja_mid jb_mid alpha50 K50 mA50 SB50 SA50 SR50'.split():q[k]=z[k]
        for name in MODES:
            for p in ('correctB','correctA','secureB','force100','known','true100'):
                q[name+'_'+p]=items[name][p]
        for k in 'wrongB force0 false100 identified sign known_lo known_hi correctB_lo correctB_hi true100_lo true100_hi'.split():q[k]=z[k]
        compact.append(q)
    return rows,compact
def main():
    a,b=method('centerMain',True,12);c,d=method('centerAux',False,8)
    summary('host_power_details',a+c)
    summary('host_power',b+d)
    kept=[r for r in b if r['sample']=='all']
    assert len(kept)==264 and sum(r['n']for r in kept)==6488064
    main=[r for r in kept if float(r['mass'])==1. and float(r['hi'])==300.]
    assert len(main)==11
    summary('host_power_one_jupiter',main)
    print('orbit draws',sum(r['n']for r in kept),sum(r['n']for r in d if r['sample']=='all'))
if __name__=='__main__':main()
