"""Convergence, epoch sensitivity, and conditional trajectory corrections."""
from robust_summary import *
from statistics import mean,stdev
from collections import Counter
def pct(z,p):
    n=(len(z)-1)*p;i=int(n)
    return z[i]if i==len(z)-1 else z[i]+(z[i+1]-z[i])*(n-i)
def stats(out,k,v):
    z=sorted(v)
    for label,p in [('50',.5),('90',.9),('95',.95),('99',.99),('max',1.)]:
        out[k+'_'+label]=pct(z,p)
def run():
    root='cold/keck_joint/dynamics/'
    v=stack(root+'*.csv')
    c=Counter(r['tag']for r in v)
    assert c=={'K3fin':5120,'K3t0':1280,'K3tight':320,'K3A':20,'K3check':96},c
    assert set(r['status']for r in v)=={'ok'}
    assert max(floats(v,'sky_err'))<1.e-8 and max(floats(v,'v_err'))<2.e-7
    assert max(floats(v,'energy'))<1.e-8
    ix={(r['tag'],r['b'],r['law'],r['epoch'],r['i']):r for r in v}
    assert len(ix)==len(v)
    err=[]
    for p in [r for r in v if r['tag']in ('K3tight','K3t0')]:
        r=ix['K3fin',p['b'],p['law'],'first',p['i']]
        assert all(r[k]==p[k]for k in 'parent row mass P e sign guard'.split())
        s={k:p[k]for k in 'tag b law i parent row mass P e sign'.split()}
        for k in 'joint sky_diff v_diff sky_Gaia future4 future8'.split():s[k]=abs(float(r[k])-float(p[k]))
        err.append(s)
    q=[s for s in err if s['tag']=='K3tight']
    print('reduction in integration tolerance',*[max(floats(q,k))for k in ['joint','v_diff','sky_Gaia','future8']])
    assert max(floats(q,'joint'))<1.e-4 and max(floats(q,'v_diff'))<1.e-5
    summary('keck_dynamics_repeat',err)
    out=[];cells=[]
    obs=[p for p in v if p['tag']in ('K3fin','K3t0')]
    fields='b law epoch'
    for a,rows in sorted(group(obs,fields).items()):
        epochs=group(rows,'parent row sign')
        v0=dict(**dict(zip(fields.split(),a)),n=len(rows),different=len(epochs),error=max(floats(rows,'energy')),
                 reference=max(floats(rows,'start_error')),geometry=min(floats(rows,'guard')),ma=min(floats(rows,'ma')),
                 min_rj=min(floats(rows,'mind')),span=median(floats(rows,'span')),version=rows[0]['version'])
        d=floats(rows,'joint')
        delta=[exp(x)for x in d]
        batch=[mean(exp(z)for z in floats(g,'joint'))for g in group(rows,'rep').values()]
        v0.update(ratio=mean(delta),batch_se=stdev(batch)/sqrt(len(batch)),batch_lo=min(batch),batch_hi=max(batch),
            peak=max(delta)/sum(delta),ess=sum(delta)**2/sum(x*x for x in delta),log_change=mean(d),
            shifted_one=sum(abs(x)>1. for x in d)/len(d),v_exceeds_one=sum(abs(x)>1. for x in floats(rows,'v_diff'))/len(d))
        for k in 'drift emax sky_diff sky_max sky_Gaia v_max v_diff joint rv_log rv_fixed retarded future1 future4 future8'.split():
            stats(v0,k,[abs(x)for x in floats(rows,k)])
        out.append(v0)
        for lo,hi in [(.5,2.),(2.,5.),(5.,10.),(10.,20.),(20.,40.01)]:
            s=[r for r in rows if lo<=float(r['P'])<hi]
            if not s:continue
            p=dict(**dict(zip(fields.split(),a)),n=len(s),lo=lo,hi=min(40.,hi))
            for k in 'joint v_diff future4 sky_Gaia'.split():stats(p,k,[abs(x)for x in floats(s,k)])
            cells.append(p)
        if a[0]=='planet':print(*a,*[round(v0[k],5)for k in 'ratio batch_se different v_diff_95 sky_Gaia_95'.split()])
    summary('keck_dynamics',out);summary('keck_dynamics_period',cells)
    summary('keck_dynamics_stress',sorted(obs,key=lambda v:abs(float(v['joint'])),reverse=True)[:50])
if __name__=='__main__':run()
