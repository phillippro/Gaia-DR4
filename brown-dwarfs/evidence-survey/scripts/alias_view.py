"""Condition on the exact two frequency bands in the independent RV tests.

All likelihoods inside a band retain their proper mass/geometry measure.
The unconditional posterior fraction includes both the narrow frequency
prior and the different stability-acceptance volume.
"""
from infrared_view import *
def run(tag='focusJoint',n=8):
    ids='kind vis band'
    q=rows(tag,'audit');a=rows(tag,'evidence');b=rows(tag,'sub')
    extra=tag=='focusPlus'
    assert len(q)==(2 if extra else 8)*n==len(set(r['base_seed']for r in q))
    if extra:
        assert all(x['kind']=='pub'and x['band']=='one'and x['candidates']=='8'for x in q)
        bound(q,'identity',1.e-9)
    assert len(a)==14*len(q) and len(b)==3*len(a)
    for v in ['verify','velocity','difference','axis','sky','direct']:bound(q,v,2.e-6)
    bound(q,'quad',.002);bound(q,'phase',.025)
    assert max(float(r.get('edge',0.))for r in q)<.00001
    for k in ('freq','mass','e','cos','norm'):
        assert max(abs(x-(1. if k=='norm'else .5))for x in floats(q,k))<(.025 if extra else .01)
    cfg=ids+' case'
    alt={key(t,'kind vis case'):t for t in read('results/infrared_models.csv')
            if t['tag']=='apHigh' and t['matched']=='0'}
    old={key(t,'kind vis case region'):t for t in read('results/infrared_regions.csv')
            if t['tag']=='apHigh' and t['matched']=='0'and t['which']=='A'}
    trials=group(rows('apHigh','audit'),'kind vis matched')
    g0={r['base_seed']:r for r in q}
    out=[];detail=[];sub=[];paired=[]
    for lab,g in labels(a,cfg):
        assert len(g)==n==len({r['rep']for r in g}) and {r['prior']for r in g}=={'0.38','0.72'}
        assert all(r['base_mass']==g0[r['base_seed']]['base_mass']for r in g)
        meta=g[0]
        p=float(meta['band_prior'])
        q0=trials[lab['kind'],lab['vis'],'0']
        volume=sum(floats(g,'base_mass'))/sum(floats(g,'n'))
        prob=p*volume/np.mean(floats(q0,'volume'))
        z=dict(**lab,pmin=meta['lower'],pmax=meta['upper'],reps=n,n=sum(int(t['n'])for t in g),
             volume=volume,frequency_prior=p,prior=prob)
        for k in ['null','A','B','both']:
            w=qdiag(z,g,k,'base_mass')
            z[k+'_skyess']=1./sum(w*w/floats(g,k+'_skyess'))
            z[k+'_skymax']=max(w*np.array(floats(g,k+'_skymax')))
            z[k+'_logavg']=qpool(g,k,'base_mass')
            if k=='A':
                for t in ('planet','p','amp','ecc','span','wide','near'):z[t]=w@floats(g,t)
        for x,y,t in [('A','null','A0'),('B','null','B0'),('both','A','bothA')]:
            contrast(z,g,x,y,t,'base_mass')
            parts=[]
            for s in ('0.38','0.72'):
                u=[r for r in g if r['prior']==s]
                parts.append(qpool(u,x,'base_mass')-qpool(u,y,'base_mass'))
            z['split_'+t]=abs(parts[0]-parts[1])
            z['flag_'+t]=int(z[x+'_ess']<500 or z[y+'_ess']<500 or z[x+'_skyess']<350 or z[y+'_skyess']<350
              or z[x+'_peak']>.02 or z[y+'_peak']>.02 or z['se_'+t]>.08 or z['split_'+t]>.13)
        pre=key(lab,'kind vis case')
        if pre in alt:
            before=alt[pre];base=old[pre+(lab['band']+'1.0',)]
            z['fraction']=prob*exp(z['A_logavg']-float(before['A_logavg']))
            z['unrestricted']=float(base['fraction'])
            z['initial_ess']=float(base['ess'])
            z['fraction_log_delta']=log(z['fraction']/z['unrestricted'])
            z['old_flag']=base['flag']
        out.append(z)
        for t in g:detail.append({k:t[k]for k in 'kind vis band case rep prior n base_mass A null B both A_ess A_peak'.split()})
    A=group(a,cfg)
    compare={key(r,ids):r for r in out if r['case']=='gaia'}
    for z in out:
        index=key(z,ids);j=compare[index];g=A[key(z,cfg)];r0=A[index+('gaia',)]
        assert [d['base_seed']for d in g]==[d['base_seed']for d in r0]
        def ll(h,t):
            if not extra:return leaveout([float(r[t])+log(float(r['base_mass']))for r in h])
            assert {x['chain']for x in h}==set(map(str,range(8)))
            return leaveout([lse([float(r[t])+log(float(r['base_mass']))for r in h if int(r['chain'])==i])for i in range(8)])
        l=ll(g,'A')-ll(g,'null')-ll(r0,'A')+ll(r0,'null')
        diff=z['ln_A0']-j['ln_A0']
        paired.append({**{k:z[k]for k in 'kind vis band case pmin pmax prior'.split()},
             'before':j['BF_A0'],'after':z['BF_A0'],'multiplier':exp(diff),'log_change':diff,
             'jack':scatter(l),'flag':int(j['flag_A0']or z['flag_A0']or scatter(l)>.08),
             'support_before':j['A_ess'],'support_after':z['A_ess'],'peak':z['A_peak'],
             'initial_fraction':j['fraction'],'final_fraction':z.get('fraction',''),
             'p_near':j['near'],'mean_span':j['span'],'BF_bothA':z['BF_bothA']})
    for lab,g in labels(b,cfg+' radius'):
        assert len(g)==n
        z=dict(**lab)
        contrast(z,g,'A','null','A0','base_mass')
        w=probs([float(r['A'])+log(float(r['base_mass'])) for r in g])
        z['ess']=1./sum(w*w/floats(g,'ess'));z['peak']=max(w*floats(g,'peak'))
        z['flag']=int(z['ess']<500 or z['peak']>.02 or z['se_A0']>.08)
        sub.append(z)
    for k,t in [('checks',q),('trials',detail),('models',out),('change',paired),('inner',sub)]:
        summary(('sdss_focus_'if extra else 'sdss_alias_')+k,t)
if __name__=='__main__':
    run()
    if '--focus'in sys.argv:run('focusPlus',16)
