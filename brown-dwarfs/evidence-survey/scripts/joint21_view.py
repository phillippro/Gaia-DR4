"""Independent HIP 66074 planet and B-binary controls."""
from robust_summary import *
from statistics import mean
from collections import Counter
def logmean(g,k):
    z=floats(g,k)
    assert len(g)==len(z)
    return lse(z)-log(len(z))
def spread(g,k):
    z=floats(g,k)
    return max(z)-min(z)
def aggregate(g,keys):
    q=dict(reps=len(g))
    for k in keys.split():
        x=floats(g,k)
        if x:
            q[k]=median(x)
            if k in ('P50','M50','M95','K50','p331','mB95','Bmass95','alpha95','e50'):
                q[k+'_min']=min(x);q[k+'_max']=max(x)
    return q
def ground():
    inp=read('cold/input/rv21.csv')
    assert Counter(r['inst']for r in inp if int(r['main']))['HN']==60
    assert sum(1 for r in inp if int(r['main']))==93
    data=stack('cold/vel21/RV*csv')
    assert max(floats(data,'check'))<1.e-6
    out=[]
    for (op,),g in sorted(group(data,'case').items()):
        q=dict(model=op,n_rv=g[0]['nr'],sites=g[0]['sites'],logz=logmean(g,'logz'),rangeZ=spread(g,'logz'),
            min_ess=min(floats(g,'ess')),peak=max(floats(g,'peak')),method=g[0]['method'],live=g[0]['n'])
        q.update(aggregate(g,'P05 P50 P95 e05 e50 e95 K05 K50 K95 omega_star50 t050 msini_edge50 mas_sini50 p331 p311 p297'))
        q['flag']=int(q['rangeZ']>1. or ('P50'in q and q['P50_max']-q['P50_min']>1.))
        out.append(q)
    summary('hip66074_rv_search',out)
    z0=next(r for r in out if r['model']=='zero')['logz']
    rows=stack('cold/velcheck/independent*csv')
    assert len(rows)==40 and max(floats(rows,'diff'))<1.e-5
    out=[]
    for (op,),g in sorted(group(rows,'model').items()):
        assert len(g)==8 and len(set(r['seed'] for r in g))==8
        q=dict(model=op,logz=logmean(g,'logz'),rangeZ=spread(g,'logz'),worst=max(floats(g,'diff')),
            min_ess=min(floats(g,'ess')),max_weight=max(floats(g,'highest')),proposed=sum(floats(g,'proposed')))
        for name in ('phase_part','broad_part','focus'):q[name]=logmean(g,'logz_'+name)
        if op=='core':
            q['zero']=z0;q['ln_over_zero']=q['logz']-z0;q['ln_broad_part_over_zero']=q['broad_part']-z0
        q.update(aggregate(g,' '.join(v+p for v in 'P e t0 omega K a_sini m_edge jitHIRES jitHN jitNEID2 jitNEID3'.split()for p in '05 16 50 84 95'.split())+' mass331'))
        out.append(q)
        if op=='core':print('reference',*[round(q[k],5)for k in ('P50','K50','e50','m_edge50','ln_over_zero','rangeZ')])
    summary('hip66074_rv',out)
def scans():
    allrows=stack('cold/joint/*.csv')
    assert max(floats(allrows,'velocity'))<1.e-5 and max(floats(allrows,'check'))<1.e-5
    keys='case m prior clock key'
    out={}
    for hot,g in sorted(group(allrows,keys).items()):
        r=dict(zip(keys.split(),hot))
        t=logmean(g,'log_ratio')
        r.update(ln=t,odds=exp(t),diff=spread(g,'log_ratio'),ess=min(floats(g,'ess')),peak=max(floats(g,'peak')),
           size=sum(floats(g,'N')),half=max(floats(g,'half')))
        r.update(aggregate(g,'M05 M16 M50 M84 M95 tilt05 tilt50 tilt95 alpha05 alpha50 alpha95 above1 above2 above3 above13 face15 mB05 mB50 mB95 above_1B'))
        r['flag']=int(r['ess']<250 or r['peak']>.025 or r['diff']>.3)
        out[hot]=r
    for k,r in out.items():
        if r['key']=='both':r['extraB']=exp(r['ln']-out[k[:-1]+('physical',)]['ln'])
    summary('hip66074_gaia',list(out.values()))
def combine():
    h=read('cold/hip/summary.csv')
    assert len(h)==9 and sum(int(r['used'])for r in h)==906 and all(r['role']=='A'for r in h)
    check=stack('cold/hip/*_verify.csv')
    assert len(check)==195 and max(floats(check,'err'))<2.e-5
    summary('cold_hip',h)
    src=[r for r in stack('cold/epochs21/he*.csv')if r['tag']!='heTest']
    assert len(src)==62*36
    for x in ('replay','rv_check','jitter_err','parity','qr'):
        assert max(floats(src,x))<1.e-5
    keys='tag frame variant clock prior rv mask guard_min'
    tab={}
    for v,g in sorted(group(src,keys).items()):
        q=dict(zip(keys.split(),v))
        for t in ('nhip','gRVS','nA','nB','nPhot','lo','hi'):q[t]=g[0][t]
        ref=logmean(g,'restricted_ref');raw=logmean(g,'logint')
        q.update(n=sum(floats(g,'n')),logrel=raw,logref=ref,ln=raw-ref,odds=exp(raw-ref),range_ln=spread(g,'paired'),
            pass_rate=mean(floats(g,'pass_rate')),min_ess=min(floats(g,'ess')),peak=max(floats(g,'peak')),minouter=min(floats(g,'essouter')),
            peakouter=max(floats(g,'maxouter')),half=max(floats(g,'half')))
        assert len(set(t['rep']for t in g))==len(g)
        q['flag']=int(q['min_ess']<250 or q['minouter']<200 or q['peak']>.02 or q['range_ln']>.2)
        q.update(aggregate(g,'M05 M50 M95 alpha05 alpha50 alpha95 above1 above3 tilt05 tilt50 tilt95 Bmass05 Bmass50 Bmass95 Bover5 Bover1'))
        if q['mask']=='ref':assert abs(q['ln'])<1.e-10
        tab[v]=q
    for v,r in tab.items():
        if r['rv']=='RVS':
            # Conditional change from including Gaia's independently
            # zero-centred velocities, with a separate noise scale.
            a=tab[v[:5]+('omit',)+v[6:]]
            r['ln_RVS']=r['logrel']-a['logrel']
            r['ln_odds_change']=r['ln']-a['ln']
    summary('hip66074_checks',list(tab.values()))
    pooled=stack('cold/hip_pool/*csv')
    assert len(pooled)==30
    for u in pooled:
        v=(u['tag'],u['frame'],'std','core',u['prior'],'RVS',u['mask'],u['guard_min'])
        r=tab[v]
        if u['prior']=='isotropic':assert abs(float(u['paired'])-r['ln'])<1.e-8
        for k in ('nA','nB','nhip','gRVS','nPhot','lo','hi','ln_RVS','range_ln','minouter','flag'):u[k]=r[k]
        if u['prior']=='isotropic'and u['frame']=='hip'and u['guard_min']=='5':
            print(u['tag'],u['mask'],*[round(float(u[k]),5)for k in ('odds','M50','M95','B5','B5_ref','Bmass95','control_Bmass95')])
        # No derived satellite constraints belong to a model which
        # explicitly fixes the satellite's signal to zero.
        if u['mask']!='both':
            for k in list(u):
                if k.startswith(('B','q','control_','PB')):u[k]=''
    summary('hip66074_joint',pooled)
if __name__=='__main__':
    ground()
    scans()
    combine()
