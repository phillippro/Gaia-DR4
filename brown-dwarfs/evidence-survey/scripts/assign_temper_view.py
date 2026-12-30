"""Report annealed direct null-to-A and null-to-B integrals separately,
with independent reverse checks. A failed path is never replaced by the
opposite path merely because the latter gives a more appealing number."""
from robust_summary import *
from statistics import mean
def weighted_log(g,k):
    v=floats(g,k)
    return lse(v)-log(len(v))
def combine(fleet=False,part=False):
    prefix='fleet' if fleet else 'assign_temper'
    if part:prefix='partial_'+prefix
    rec=stack('tables/fleet_runs_*.csv' if fleet else 'tables/tcompare_*.csv')
    allbetas=stack('tables/fleet_steps_*.csv' if fleet else 'tables/tlevels_*.csv')
    if not rec:return
    for r in rec:
        if not fleet:
            assert r['key']=='archive206'
            r.update(hd='206893',spec='HK_source_1_B_0')
        r.update(ln_aug=float(r.get('ln_HK',r['lnBF'])))
        if 'ln_HK' in r:
            assert abs(r['ln_aug']-float(r['lnBF'])-float(r['vel_signal'])+float(r['vel_base']))<1.e-9
        assert max(float(r[k]) for k in ['delta_check','stellar_check','prior_check','inversion'])<1.e-5
        if r['window']=='common':assert float(r['geom'])==1.
    if not part and not fleet:assert len(rec)==70
    cols='key case window mask reverse rep'
    path=group(allbetas,cols);rr=group(rec,cols)
    assert len(path)==len(rr)==len(rec)==len(set(v['seed'] for v in rec))
    for a,(r,) in rr.items():
        v=sorted(path[a],key=lambda s:int(s['step']))
        assert int(r['steps'])==len(v) and float(v[-1]['beta'])==1.
        assert all(float(y['beta'])>float(x['beta']) for x,y in zip(v,v[1:]))
        assert abs(float(v[-1]['ln_ratio'])-(1.-2.*int(r['reverse']))*float(r['lnBF']))<1.e-8
        assert float(v[-1]['parents'])==float(r['parents'])
    names='hd key case window which mask reverse'
    sums=[]
    for k,v in sorted(group(rec,names).items()):
        t=dict(zip(names.split(),k))
        t.update(nrep=len(v),sources=len(set(r['source'] for r in v)),N=sum(int(r['n']) for r in v),spec=v[0]['spec'])
        join(t,v,'lnBF ln_aug P mB mA MB alpha q near3 high_e highA geom parents original steps n moves vel_eff dL image AL RV')
        for s,a in [('lnBF','factor'),('ln_aug','aug')]:
            t[a]=exp(weighted_log(v,s))
            for b in ('lo','hi'):t[a+'_'+b]=exp(t[s+'_'+b])
            t[a+'_spread']=t[s+'_hi']-t[s+'_lo']
        t['low_overlap']=int(t['parents_lo']<100 or t.get('vel_eff_lo',500)<100)
        t['caution']=int(t['low_overlap'] or t['sources']<2 or max(t['factor_spread'],t['aug_spread'])>.32)
        sums.append(t)
    ans=[]
    names='hd key case window'
    for k,g in sorted(group(sums,names).items()):
        q={(u['which'],int(u['reverse'])):u for u in g}
        if any((i,0) not in q for i in ('A','B')):
            assert fleet or part
            continue
        t=dict(zip(names.split(),k));t['spec']=g[0]['spec']
        back=all((i,1) in q for i in ('A','B'))
        if not fleet and not part:assert back and len(q)==4
        t.update(reverse=int(back),parent_min=min(row['parents_lo'] for row in g),nrep=len(q),draws=sum(row['N'] for row in g))
        for a in ('factor','aug'):
            for label,b in [('A',0),('B',0),('Arev',1),('Brev',1)]:
                if b and not back:continue
                item=q[label[0],b]
                for s in ('','_lo','_hi'):t[a+'_'+label+s]=item[a+s]
            p=lambda key:t[a+'_'+key]
            t[a+'_BA']=p('B')/p('A')
            t[a+'_BAlo']=p('B_lo')/p('A_hi')
            t[a+'_BAhi']=p('B_hi')/p('A_lo')
            if back:
                t[a+'_revBA']=p('Brev')/p('Arev')
                for x in 'AB':t[a+'_delta_'+x]=log(p(x+'rev')/p(x))
                t[a+'_all_low']=min(p('B_lo'),p('Brev_lo'))/max(p('A_hi'),p('Arev_hi'))
                t[a+'_all_high']=max(p('B_hi'),p('Brev_hi'))/min(p('A_lo'),p('Arev_lo'))
        for tag in 'AB':
            c=q[tag,0]
            gap=max(abs(t[a+'_delta_'+tag]) for a in ('factor','aug')) if back else 0.
            t['warn_'+tag]=int(max(u['caution'] for u in g if u['which']==tag) or gap>.25)
            for col in ['mA','mB','alpha','q','high_e','near3','geom','steps','P','MB']:
                t[tag+'_'+col]=c[col+'_mid']
        t.update(warn=max(t['warn_A'],t['warn_B']),Bchange=t['aug_B']/t['factor_B'],Achange=t['aug_A']/t['factor_A'])
        ans.append(t)
    summary(prefix+'_runs',rec);summary(prefix+'_checks',sums);summary(prefix,ans)
if __name__=='__main__':
    combine('--fleet' in sys.argv,'--part' in sys.argv)
