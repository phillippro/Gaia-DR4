"""Signed brightness predictions on unsummed epochs and instruments."""
from ground_view import *
def forecast():
    fit=rows('phaseMain/fit_*.csv',33)
    pred=rows('phaseMain/forecast_*.csv',33)
    unique(fit,'job trial');unique(pred,'job channel trial days subset')
    assert len(fit)==66
    check(fit,'check',1.e-6)
    for r in fit:
        assert int(r['n'])==4095 and n(r,'peak')>=n(r,'base')-1.e-5
        assert abs(n(r,'cycles'))<1.50001
        assert n(r,'period05')<=n(r,'period16')<=n(r,'period50')<=n(r,'period84')<=n(r,'period95')
        if r['training']=='postGaia':assert n(r,'start')>=1860.
        if r['training']=='preTESS':assert n(r,'end')<=1720.
    scores=[];sub=[];key='job channel trial days'
    for lab,g in grouped(pred,key):
        r,=[q for q in g if q['subset']=='full']
        a=[q for q in g if q['subset']!='full']
        if a:
            for k in ('norm','dot','n_obs'):
                assert abs(sum(n(q,k)for q in a)-n(r,k))<1.e-6*max(1.,abs(n(r,k)))
        for v in g:
            assert int(v['n'])==16383
            assert abs(n(v,'amp')/n(v,'block_err')-n(v,'z'))<1.e-7
            assert abs(n(v,'amp')*n(v,'norm')-n(v,'dot'))<1.e-5
            assert n(v,'all_parts')>=n(v,'two')
            if v['subset']=='full':assert n(v,'either')>=n(v,'two')and n(v,'family')>=n(v,'right')
            if v['training']=='postGaia'and v['survey']=='Gaia':assert n(v,'last')<n(v,'start')
        scores.append(r);sub+=a
    output('phase_models',fit);output('phase_tests',scores);output('phase_parts',sub)
    # Independently reconstructed powers from the original period tests.
    g=rd(S/'results/optical_tess.csv')
    z=[]
    for r in scores:
        if r['trial']!='fixed'or r['survey']!='TESS'or r['training']!='field'or n(r,'days')!=2.:continue
        if r['label']not in ('ztf30A','ztf33B','ztf33A'):continue
        k=r['star'][:3];chn=r['channel']
        if chn[:3]=='FFI':
            site=chn[-1];data=[t for t in g if t['key']==k and t['label']==r['label']and t['site']==site and t['tag']=='ffScene']
        else:data=[t for t in g if t['key']==k and t['label']==r['label']and t['case']==chn and t['site']=='cal']
        v,=data
        chi=n(r,'amp')**2*n(r,'norm');full=n(v,'power')
        assert chi<full+1.e-5,(k,chn,chi,full)
        z.append(dict(star=r['star'],channel=chn,frequency=1./n(r,'target'),one=chi,two=full,extra=full-chi))
    output('phase_checks',z)
def sensitivity():
    data=rows('transferOpt/sectors_*.csv',36);resp=rows('transferOpt/models_*.csv',36)
    j=rows('transferOpt/inject_*.csv',36)
    unique(resp,'job channel response');unique(j,'job channel response sector');unique(data,'job channel part days')
    assert len(resp)==36*3*7
    check(j,'check',1.e-6)
    A=by(j,'job channel response')
    for r in resp:
        g=A[r['job'],r['channel'],r['response']]
        assert len(g)==n(r,'sectors')
        t=lambda x,w:np.average([n(p,x)for p in g],weights=[n(p,w)for p in g])
        assert abs(t('estimate','weight')-n(r,'after'))<1.e-7
        assert abs(t('raw','weight0')-n(r,'before'))<1.e-7
        if r['case']=='full'and r['channel']==r['star'][-1]and r['response']=='fitted':
            assert abs(n(r,'ideal')-1.)<1.e-6
    summary=[];ng=by(resp,'job channel')
    for lab,g in grouped(data,'job channel part'):
        assert len(g)==2 and len(set(r['phase_amp']for r in g))==1
        for r in g:
            assert n(r,'upper')>=abs(max(n(r,'phase_amp'),0.))
            assert n(r,'upper_free')>=n(r,'free_amp')
        if lab['part']!='all':continue
        h=ng[lab['job'],lab['channel']]
        q,=[v for v in h if v['response']=='fitted']
        u=dict(**q)
        for k in ('phase_amp','upper','free_amp','upper_free','upper_relative','free_relative','before','after','null'):
            u['max_'+k]=max(n(v,k)for v in g)
        for k in ('ideal','refit'):
            w=[n(x,k)for x in h]
            u[k+'_minimum']=min(w);u[k+'_maximum']=max(w)
        assert abs(u['max_phase_amp']-n(q,'before'))<1.e-6
        if u['refit_minimum']>0.:
            u['scaled']=u['max_upper_relative']/u['refit_minimum']
            u['free_scaled']=u['max_free_relative']/u['refit_minimum']
        summary.append(u)
    output('phase_response',summary);output('phase_sectors',data)
    output('phase_injected',resp);output('phase_transfer',j)
def optical():
    x=rows('regular/seasons_*.csv',24);z=rows('regular/alias_*.csv',24)
    check(x,'grid_check',1.e-5);check(x,'fft',1.e-6);check(x,'metric',2.e-6)
    unique(x,'index part rule');unique(z,'index trial')
    summary=[]
    for k,g in grouped(x,'index rule'):
        t,=[u for u in g if u['part']=='all']
        v=[u for u in g if u['part']!='all']
        assert v
        summary.append(dict(**t,tests=len(v),positive=sum(n(a,'gain')>0 for a in v),
                        recovered=sum(n(a,'near')<1. for a in v),total=sum(n(a,'gain')for a in v)))
    assert len(summary)==96
    output('regular_optical',summary);output('regular_predictions',x)
    output('regular_alias',z)
def calibration():
    x=rows('regularNull/null_*.csv',96)
    assert len(x)==96*12
    check(x,'fft',1.e-6);check(x,'check',1.e-5)
    d=by(rd(S/'results/regular_optical.csv'),'index rule')
    cal=[]
    for lab,g in grouped(x,'star mode band index days rule'):
        assert len(g)==len(set(r['rep']for r in g))==len(set(r['seed']for r in g))==8
        for k in ('ge','high'):assert all(n(r,k)<=n(r,'draws')for r in g)
        assert max(n(r,'obs')for r in g)-min(n(r,'obs')for r in g)<1.e-6
        full=d[lab['index'],'free'][0]
        rule=lab['rule']
        if rule!='nearFree':
            v=n(full,'log_avg')if rule=='average'else n(d[lab['index'],rule][0],'grid')
            assert abs(v-n(g[0],'obs'))<1.e-6
        draws=sum(n(r,'draws')for r in g);a=sum(n(r,'ge')for r in g);b=sum(n(r,'high')for r in g)
        assert draws==2048 and 0<=a<=b
        cal.append(dict(**lab,draws=draws,observed=g[0]['obs'],ge=a,ge_scan=b,p=(1.+a)/(1.+draws),scan=(1.+b)/(1.+draws)))
    output('regular_null',cal)
if __name__=='__main__':
    import sys
    f={'forecast':forecast,'response':sensitivity,'train':optical,'null':calibration}
    for k in sys.argv[1:]or f:f[k]()
