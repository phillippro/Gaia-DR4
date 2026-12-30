"""Summarize the matched and legacy LP 312-49 light and velocity models.

Each cell averages integrals over independent Sobol shifts, normalized
to the same input sky and brightness measures. The sky-ratio column
includes the unnormalized hierarchy screen. Predictive ratios divide
by that branch's own sky integral, conditional on the same screen.
Do not infer population odds from these conditional comparisons.
"""
from keck_view import *
from statistics import stdev
STUB='cold/keck_joint/'
def ingest(tag):
    old=tag.startswith('v')
    loc='cold/light_velocity/'if old else STUB
    count={'core':160,'cut':32,'evol':48,'testShape':60,'vRed':48,'vFull':108,'vRFull':42}
    paths=sorted(D.glob(loc+tag+'_*.csv'))
    assert len(paths)==count[tag],(tag,len(paths))
    rows=[]
    seen=set()
    for path in paths:
        v=read(path)
        assert v[0]['tag']==tag
        assert v[0]['seed']not in seen
        seen.add(v[0]['seed'])
        for r in v:
            if old:
                r.update(match='legacy',rule=r['recipe'],mode=r['source'],ln=r['logint'],peakouter=r['highouter'])
            else:r.update(noise='std')
            rows.append(r)
    return rows
def describe(g):
    vals=aggregate(g,'ln')
    p=floats(g,'ln')
    assert all(0.<float(r['ess'])<=float(r['n'])+1.e-4 for r in g)
    assert len(set(r['rep']for r in g))==len(g)
    o=[lmean(floats(s,'ln'))for s in group(g,'origin').values()]
    vals.update(origin_spread=max(o)-min(o),se_rel=stdev(exp(x-vals['ln'])for x in p)/sqrt(len(p)),
                proposed=sum(int(r['n'])for r in g),kept=mean(floats(g,'rate')),
                worst_outer=max(floats(g,'peakouter')),min_outer=min(floats(g,'essouter')))
    vals['warn']=int(check(vals)or vals['se_rel']>.07 or vals['origin_spread']>.2)
    # Unstable when few draws support most of a cell. The stricter
    # diagnostic above is also triggered by a single noisy replicate.
    vals['poor']=int(vals['peak']>.05 or vals['ess']<100. or vals['se_rel']>.12 or vals['origin_spread']>.35)
    return vals
def delta(g,k):
    x={int(t['rep']):float(t['ln'])for t in g}
    y={int(t['rep']):float(t['ln'])for t in k}
    assert x.keys()==y.keys()
    return {i:x[i]-y[i]for i in x}
def run():
    scores=[];diag=[];audit=[];full={}
    fields='mode match noise rule cut'
    for tag in ('core','cut','testShape','evol','vFull','vRFull','vRed'):
        g=ingest(tag);old=tag.startswith('v')
        base='base'if old else 's15';drift='shift'if old else 'drift'
        r0=[r for r in g if r['test']=='sky'and r['cut']=='5']
        checks=dict(family=tag,independent=len(r0),draws=sum(int(u['n'])for u in r0))
        for k in 'replay qr velocity rvs covariance jacobian mesh quadrature hyper_error quadrature_scale'.split():
            if floats(g,k):checks[k]=max(floats(g,k))
        audit.append(checks)
        for t,a in sorted(group(g,fields).items()):
            desc=dict(family=tag,**dict(zip(fields.split(),t)))
            by=group(a,'branch test')
            d={u:describe(k)for u,k in by.items()}
            for (b,m),z in sorted(d.items()):
                diag.append(dict(**desc,branch=b,test=m,**z))
                if tag=='core'and t[-1]=='5':full[b,m]=z
                variation=delta(by[b,m],by[b,'sky'])
                h=d[b,'sky']
                val=z['ln']-h['ln']
                now=dict(**desc,branch=b,test=m,repeats=z['n'],ln_sky=h['ln'],ln_data=val,
                         sky_acceptance=h['kept'],combined=z['ln'],ess=z['ess'],peak=z['peak'],
                         se_rel=z['se_rel'],warn=z['warn'],poor=z['poor'])
                for name,c,q in [('zero','zero',m),('A','star',m),('planet','planet',m),('subA','smallA',m),
                                 ('offset','zero',drift),('baseline','zero',base)]:
                    if (c,q)not in d:continue
                    if name in ('baseline','offset')and m in ('sky','rvs','keckA','keckB','keck','lines','tie'):continue
                    u,v=d[c,q],d[c,'sky'];W=[z,h,u,v]
                    now.update({f'sky_{name}':exp(h['ln']-v['ln']),f'predict_{name}':exp(val-u['ln']+v['ln']),
                         f'joint_{name}':exp(z['ln']-u['ln']),f'poor_{name}':max(x['poor']for x in W)})
                    if name in ('zero','A','offset'):
                        r=delta(by[c,q],by[c,'sky'])
                        vs=[variation[i]-r[i]for i in r.keys()&variation.keys()]
                        now.update({f'lo_{name}':exp(min(vs)),f'hi_{name}':exp(max(vs)),f'n_{name}':len(vs)})
                scores.append(now)
    summary('keck_light_choices',scores)
    summary('keck_light_support',diag);summary('keck_light_checks',audit)
    core=[r for r in scores if r['family']=='core'and r['cut']=='5']
    summary('keck_light_core',core)
    subset=[r for r in core if r['branch']=='planet']
    for r in subset:
        if r['test']in ('s15','s25','hhalf','analog','hcauchy','sky','rvs','drift'):
            print(r['test'],*[round(r.get(k,float('nan')),4)for k in 'sky_A predict_A joint_A predict_zero predict_offset ess peak se_rel poor_A'.split()])
    raw=stack(STUB+'verify/core*.csv')
    assert len(raw)==64 and sum(int(r['verified'])for r in raw)==4800
    assert max(floats(raw,'error'))<1.e-7
    p=stack(STUB+'pool/*.csv')
    q=[r for r in p if r['tag']==('plan' if r['branch']in ('sub','smallA')else 'final')]
    assert len(q)==40 and len(p)==70
    for r in q:
        v=full[r['branch'],r['test']]
        for k,t in [('integral','ln'),('ess','ess'),('peak','peak')]:
            assert abs(float(r[k])-v[t])<1.e-7*max(1.,v[t]),(r['branch'],r['test'],k)
        r['poor']=v['poor'];r['warn']=v['warn']
        r['n_stored']=r['sample']
        if r.get('Bmass50',''):assert float(r['qcheck'])<.2
    summary('keck_light_orbit',q)
if __name__=='__main__':run()
