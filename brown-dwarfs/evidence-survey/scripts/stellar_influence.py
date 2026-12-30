"""How much stellar-period weight changes on omitting one date.

For each model, log p(yi|y-i) = -log E_y[1/p(yi|theta,y-i)].
The dated test uses the actual correlated covariance, not an independent
residual approximation. Log weights include the original period volume.
An unstable importance deletion is a prompt for an explicit refit.
"""
from robust_summary import *
from statistics import mean
from rvc_view import raw,v
def bands():
    rows=[x for x in raw('abbar') if x['label']=='nominal' and x['tag']=='first']
    checks=[x for x in raw('abdelete') if x['tag']=='first' and x['N']=='8192']
    perturb=[x for x in raw('abperturb') if x['tag']=='first' and x['N']=='8192']
    assert max(floats(perturb,'test_error'))<1.e-6
    nbase={'72946':'n72','4747':'n47','13724':'n13'}
    rates=group(rows,'key case band rep link')
    def choose(rs,names):
        d=group(rs,names)
        assert all(len(z)==1 for z in d.values())
        return {k:x[0] for k,x in d.items()}
    base='key case band rep slot'
    rv=choose(checks,base+' inst kind indices')
    alt=choose(perturb,base+' case_id')
    comparison=[];summary1=[];effects=[];unusual=[]
    for k,r in rv.items():
        key,case,band,rep,slot,inst,kind,idx=k
        if band.startswith('n'):continue
        dest=r['hd'];n0=nbase[dest];b=rv[(key,case,n0,*k[3:])]
        for c in ['t','low','high','velocity','n']:assert r[c]==b[c]
        u=rates.get((key,case,band,rep,'A0' if slot=='0' else 'AB_B'))
        if not u:continue
        z,=u
        gain=v(r,'log_predict')-v(b,'log_predict')
        est=v(z,'ell');norm=v(z,'prior')
        assert abs(norm*exp(est)-v(z,'contribution'))<1.e-8*max(1.,v(z,'contribution'))
        weak=max(int(b['weak']),int(r['weak']))
        x={c:r[c] for c in 'hd key case band rep slot inst kind indices n t low high velocity error'.split()}
        x.update(log_gain=gain,adjustment=-gain,old=norm*exp(est),new=norm*exp(est-gain),old_ln=est,new_ln=est-gain,
            ess=min(v(b,'eff'),v(r,'eff')),top=max(v(b,'peak'),v(r,'peak')),weak=weak,
            low_residual=b['conditional'],low_z=b['deviation'],high_z=r['deviation'],high_residual=r['conditional'],
            effect=r['model_effect'],eff05=r['effect05'],eff95=r['effect95'])
        comparison.append(x)
    for k,r in alt.items():
        key,case,band,rep,slot,law=k
        if band.startswith('n'):continue
        z=rates.get((key,case,band,rep,'A0' if slot=='0' else 'AB_B'))
        if not z:continue
        z,=z;n0=nbase[r['hd']]
        b=alt.get((key,case,n0,rep,slot,law))
        assert b is not None or law in ('low_e','beta13')
        add=v(r,'ln')-(v(b,'ln') if b else 0.)
        s=dict(key=key,case=case,band=band,rep=rep,slot=slot,law=law,hd=r['hd'],
            gain=add,nominal=z['contribution'],adjusted=v(z,'contribution')*exp(add),nom_ln=z['ell'],
            new_ln=v(z,'ell')+add,min_ess=min(v(r,'ess'),v(b,'ess') if b else 1.e30),
            largest=max(v(r,'peak'),v(b,'peak') if b else 0.),weak=max(int(r['weak']),int(b['weak']) if b else 0))
        effects.append(s)
    for k,t in sorted(group(comparison,'hd band slot inst kind indices').items()):
        assert len(t)<=3
        if len(t)!=3:continue
        r={s:t[0][s] for s in 'key case hd band slot inst kind indices n t low high velocity error'.split()}
        join(r,t,'log_gain old new low_residual high_residual low_z high_z effect eff05 eff95')
        r.update(min_ess=min(floats(t,'ess')),max_peak=max(floats(t,'top')),
                 weak=int(max(floats(t,'weak')) or r['log_gain_hi']-r['log_gain_lo']>.6),
                 abs_log=abs(r['log_gain_mid']))
        summary1.append(r)
    changed=[]
    for k,t in sorted(group(effects,'hd band slot law').items()):
        if len(t)<3:continue
        r={s:t[0][s] for s in 'hd key case band slot law'.split()}
        r.update(min_ess=min(floats(t,'min_ess')),max_peak=max(floats(t,'largest')))
        join(r,t,'gain nominal adjusted nom_ln new_ln')
        r.update(weak=int(max(floats(t,'weak')) or r.get('gain_hi',0.)-r.get('gain_lo',0.)>.7))
        changed.append(r)
    for k,t in sorted(group(summary1,'hd band slot').items()):
        for groupname in ('single','joint','year'):
            y=[x for x in t if x['kind'].startswith(groupname)]
            if not y:continue
            for i,v0 in enumerate(sorted(y,key=lambda z:-z['abs_log'])[:5]):
                unusual.append(dict(v0,component=groupname,rank=i+1))
                if not i and groupname=='single' and k[-1]=='0':
                    print(k,v0['inst'],v0['t'],round(v0['log_gain_mid'],2),round(v0['min_ess']),v0['weak'])
    summary('stellar_deletions_runs',comparison);summary('stellar_deletions',summary1)
    summary('stellar_influential_dates',unusual);summary('stellar_errors',changed)
    summary('stellar_errors_runs',effects)
if __name__=='__main__':bands()
