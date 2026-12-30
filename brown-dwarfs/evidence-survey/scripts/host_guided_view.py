"""Correct for the guided proposal before comparing models on J1351 A.

Average integrated likelihoods across independent scrambles, with the
accepted prior measure as the weight. Report uncertainty in the ratio,
separately for every RV extraction. Never multiply evidence ratios from
different reductions of the same exposures.
"""
from pair_views import *
import numpy as np
BASE='tag code form kind vis nrv law matched'
def key(row,k):return tuple(row[c]for c in k.split())
def members(q):return ['null','A','B']+(['both']if q['matched']=='0'else [])
def qdiag(z,g,k,wt):
    x=np.log(floats(g,wt))+np.array(floats(g,k))
    w=np.exp(x-lse(x))
    v=floats(g,k+'_ess')
    peak=floats(g,k+'_peak')
    z[k+'_ess_min']=min(v)
    z[k+'_ess']=1./sum(w*w/v)
    z[k+'_peak_max']=max(peak);z[k+'_peak']=max(w*peak)
    z[k+'_sd']=rms(g,k)
    z[k+'_flag']=int(min(v)<100 or max(peak)>.05 or z[k+'_sd']>.20)
    return w
def calibrations():
    v=rows('jointFine','test')
    assert len(v)==4
    for k,q in [('edge',1.e-6),('direct',1.e-6),('pipe',1.e-6),('quad',1.e-4),('pquad',1.e-4)]:bound(v,k,q)
    summary('guide_quadrature',v)
def run(full):
    calibrations()
    content=[];tests=[];fine=[];large=[];calib=[];missing=[]
    specs=[('priorTry',4,1),('pixelTry',12,1),('priorJoint',64,8),('pixelJoint',64,8),('pixelAlt',48,6),('pixelMasks',30,5)]
    for tag,total,n in specs:
        support=rows(tag,'support')
        if not full and len(support)<total:continue
        assert len(support)==total and len({r['base_seed']for r in support})==total,(tag,len(support),total)
        pilot=int(n==1)
        for k in ('equal','axis','verify','verify_sky','direct'):bound(support,k,4.e-6)
        if tag!='priorTry':
            bound(support,'quad',.002)
        by={x['base_seed']:x for x in support}
        for r in support:
            assert int(r['samples'])==int(r['N'])*int(r['repeat'])
            assert float(r.get('edge',0.))<1.e-5
            assert abs(float(r['norm'])-1.)<.015
            assert abs(float(r['xphi']))<.03
            assert max(abs(float(r[k])-.5)for k in ('unitP','unitmass','e0','inc'))<.012
            assert int(r['nrv'])==(70 if r['vis']=='all'else 57)
            r['pilot']=pilot
        calib+=support
        a=rows(tag,'result');f=rows(tag,'regions');p=rows(tag,'largest')
        assert len(a)==3*total and len(p)==32*total
        group0=group(f,BASE+' method')
        for lab,g in labels(a,BASE+' method'):
            assert n==len(g)==len(set(i['rep']for i in g))==len(set(i['base_seed']for i in g))
            for v in g:
                q=by[v['base_seed']]
                assert v['used']==q['accepted'] and abs(float(v['base_mass'])/int(q['samples'])-float(q['valid']))<1.e-8
            obs=[by[x['base_seed']]for x in g]
            z=dict(**lab,pilot=pilot,reps=n,draws=sum(floats(obs,'samples')),accepted=sum(floats(g,'used')),
                   volume=sum(floats(g,'base_mass'))/sum(floats(obs,'samples')),
                   worst_quad=max(floats(obs,'quad')),normalization=max(abs(v-1)for v in floats(obs,'norm')))
            den=np.array(floats(g,'base_mass'));wt={'prior':den/den.sum()}
            for k in members(lab):
                wt[k]=qdiag(z,g,k,'base_mass')
                qmid(z,g,' '.join(k+'_'+t for t in ('pA','planet','ampA','period','m','amp')))
            for x,y,d in [('A','null','A0'),('B','null','B0'),('B','A','BA')]+(
                [('both','A','bothA'),('both','B','bothB'),('both','null','both0')]if 'both'in wt else []):
                contrast(z,g,x,y,d,'base_mass')
                z['half_'+d]=max(abs(float(u[x+'_half'])-float(u[y+'_half']))for u in g)
                z['flag_'+d]=int(z[x+'_flag'] or z[y+'_flag'] or n<4 or z['se_'+d]>.10)
            content.append(z)
            v=group0.pop(tuple(lab.values()))
            for label,h in labels(v,'region'):
                hh={q['base_seed']:q for q in h}
                assert len(h)==len(hh)
                if len(h)!=len(g):
                    assert label['region'].split('_')[0] in ('one','two','three')
                    missing.append(dict(**lab,**label,pilot=pilot,present=len(h),required=len(g),
                                        reason='Fewer than ten samples in at least one integration'))
                    continue
                a1=[hh[x['base_seed']]for x in g]
                r=dict(**lab,**label,pilot=pilot,reps=n,sampled=sum(floats(a1,'count')),
                       prior=wt['prior']@floats(a1,'prior_mass'))
                for k in members(lab):
                    p1=wt[k]*np.exp(floats(a1,k))
                    r[k]=p1.sum()
                    y=p1/r[k]
                    r[k+'_ess']=1./sum(y*y/floats(a1,k+'_ess'))
                    r[k+'_peak']=max(y*floats(a1,k+'_peak'))
                for x,y,d in [('A','null','A0'),('B','null','B0')]:
                    r['conditional_'+d]=z['BF_'+d]*r[x]/r[y]
                    r['outside_'+d]=z['BF_'+d]*(1.-r[x])/(1.-r[y]) if r[y]<1.-1.e-8 else ''
                fine.append(r)
        assert not group0
        for lab,g in labels(p,'base_seed which'):
            assert len(g)==16
            if g[0]['matched']=='1'and g[0]['which']=='both':continue
            top,=[r for r in g if int(r['rank'])==1]
            assert 0<float(top['planet'])<=13.0001
            large.append(dict(**top,pilot=pilot,top16=sum(floats(g,'weight'))))
    for lab,h in labels(fine,BASE+' method'):
        main=[v for v in h if v['region']in ('first','short','mid','late','long')]
        assert len(main)==5 and len(set(r['region']for r in main))==5
        for k in ['prior']+members(lab):assert abs(sum(floats(main,k))-1.)<1.e-6
    if missing:summary('guide_incomplete',missing)
    for label,h in labels(content,BASE):
        d={u['method']:u for u in h};assert set(d)=={'sky','joint','rv'}
        if label['matched']=='0':
            for key in ('BA','bothA','A0'):
                r=dict(**label,contrast=key,pilot=d['joint']['pilot'])
                r.update({k:x['BF_'+key]for k,x in d.items()})
                r['joint_over_sky']=r['joint']/r['sky'];r['joint_over_rv']=r['joint']/r['rv']
                tests.append(r)
    for label,h in [('evidence',content),('support',calib),('regions',fine),('dominant',large),('contributions',tests)]:
        summary('guide_'+label,h)
    main=[r for r in content if not r['pilot']and r['method']=='joint']
    print('final totals',len(main),'with flags',sum(r['flag_A0']for r in main),sum(r['flag_B0']for r in main))
if __name__=='__main__':run('--full'in sys.argv)
