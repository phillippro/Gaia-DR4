"""Combine exact independent repeat integrals for CD B and keep conditional aliases."""
from robust_summary import *
from scipy.special import logsumexp
import numpy as np
def evidence(z):
    Z={};logs=[]
    for j in range(4):
        a=[r for r in z if int(r['model'])==j]
        L=floats(a,'ln_final')
        assert L
        Z[j]=logsumexp(L)-log(len(L))
    return Z,gaps(Z)
def run():
    votes=stack('spectral/unique_votes_rawseg*.csv')
    refs=read('results/cd_unique.csv')
    params=stack('spectral/combined_parameters_raw*.csv')
    hist=stack('spectral/combined_period_raw*.csv')
    result=[];summary24=[];channels=[];mix=[]
    for (name,k),g in sorted(group(params,'data law').items()):
        src=name.replace('union','seg');laws=k.split('+')
        w=[r for r in votes if r['data']==src and r['case']=='continue' and r['region']=='any' and r['law'] in laws]
        assert len(w)==len(laws)*16
        z,terms=evidence(w)
        num=[evidence(q)[1] for q in group(w,'rep').values()]
        d=dict(data=name,law=k,nlaws=len(laws),**terms)
        join(d,num,'ln_A0 ln_B0 ln_AB_A ln_mixed BF_mixed',[min,max],['min','max'])
        v,=[r for r in refs if r['case']=='continue' and r['law']==k and r['data']==src and r['pA']=='0.5']
        assert abs(float(v['ln24'])-d['ln_mixed'])<1.e-7
        a,=[r for r in g if r['host']=='mix' and int(r['rep'])==-1]
        assert abs(float(a['lnB'])-d['ln_mixed'])<1.e-7
        for q,y in [('peak_after','focus'),('alias_after','alias110'),('adjacent_after','within_5d')]:
            assert abs(float(v[q])-float(a[y]))<1.e-7
        w0=[r for r in g if r['host']=='mix' and int(r['rep'])>=0]
        a=dict(a);join(a,w0,'Pb50 Kb50 ms50 alphaB50 within_5d focus alias110',[min,max],['min','max'])
        a.update(BF=d['BF_mixed'],n_law=len(laws),update=v['update'],pre=v['BF22'])
        summary24.append(a);result.append(d)
        if len(laws)==1:continue
        def ln(s):return logsumexp(floats(s,'ln_final'))
        slots=[]
        for h in (0,1):
            t=[r for r in w if int(r['model'])//2==h]
            N=ln(t)
            for law in laws:
                b=[r for r in t if r['law']==law]
                slots.append(dict(data=name,B=h,law=law,weight=exp(ln(b)-N),
                    fraction_A=exp(ln([r for r in b if int(r['model'])%2])-ln(b))))
            assert abs(sum(p['weight'] for p in slots[-7:])-1.)<1.e-8
        channels+=slots
        for pa in [0.,.01,.05,.10,.25,.5,.75,.9,1.]:
            base=(1.-pa)+pa*terms['BF_A0']
            bf=((1.-pa)*terms['BF_B0']+pa*terms['BF_AB0'])/base
            for prior in [.001,.01,.05,.10,.2,.5]:
                probability=prior*bf/(1.-prior+prior*bf)
                mix.append(dict(data=name,prior_A=pa,prior_B=prior,factor_B=bf,posterior_B=probability))
    assert len(result)==24 and len(channels)==42
    for (name,k),g in group(hist,'data law').items():
        assert len(g)==768 and abs(sum(floats(g,'prob'))-1.)<1.e-8
    summary('cd24_odds',result);summary('cd24_posterior',summary24)
    summary('cd24_density',hist);summary('cd24_noise',channels);summary('cd24_priors',mix)
if __name__=='__main__':run()

