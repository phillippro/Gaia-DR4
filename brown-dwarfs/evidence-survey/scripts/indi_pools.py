"""Validation for physical-mass cells in the epsilon Indi Ba and Bb search.

Keep the proposal families, the alternative noise calibrations, and the
two physical hosts separate. Normalise identical priors by the same
independent simulation. This makes nested data comparisons meaningful.
"""
from robust_summary import *
from statistics import mean, stdev
def same(a,b,tol=2.e-8):
    assert abs(float(a)-float(b))<tol*max(.00001,abs(float(a))), (a,b)

def reference():
    base=group(read('results/indi_mass_direct.csv'),'setting model')
    def cell(k,j):
        x,=base[k,j]
        assert x['law']=='mass'
        return tuple(map(float,(x['lo'],x['hi'],x['l'],x['h'])))+(j,)
    survival=stack('indi/arcstats/survival_*csv')
    checks=group(survival,'summary j')
    # Same simulation may have been used to scale two different estimates.
    # Keep one contribution per independent prior seed.
    shares=defaultdict(dict)
    for (label,j),g in checks.items():
        x,=[a for a in g if a['rep']=='mix']
        single=[a for a in g if a['rep']!='mix']
        p=cell(x['cell'],j)
        assert x['years']=='220'
        assert sum(int(a['n']) for a in single)==int(x['n'])
        assert sum(int(a['count']) for a in single)==int(x['count'])
        assert ',' not in x['priors']
        for a in single:
            k=(a['priors'],a['rep']);v=int(a['count']),int(a['n'])
            assert shares[p].setdefault(k,v)==v
            same(v[0]/v[1],a['frac'])
    priors={};common=[]
    for p,x in sorted(shares.items()):
        lo,hi,m1,m2,j=p
        tot=sum(n for k,n in x.values())
        retained=sum(k for k,n in x.values())
        support=retained/tot
        row=dict(side=['Ba','Bb'][int(j)-1],lo=lo,hi=hi,m1=m1,m2=m2,
                   n_prior=tot,contributing=' '.join(sorted(set(t[0] for t in x))),
                   retained=retained,years=220,support=support,
                   rel_error_prior=sqrt((1.-support)/retained))
        priors[p]=row;common.append(row)
    summary('indi_mass_support',common)
    rows=[]
    refs=group(stack('indi/arcstats/evidence_*csv'),'summary j law rep')
    blocks=group(stack('indi/arcstats/selection_*csv'),'tag j')
    for q in stack('indi/arcstats/pool_*csv'):
        key,j,tag=q['cell'],q['j'],q['tag']
        prior=priors[cell(key,j)];f=prior['support']
        d,=base[key,j]
        a,=refs[tag,j,'dynamical','mix']
        e,=refs[tag,j,'ellipse','mix']
        s=blocks[tag,j]
        assert len({z['rep'] for z in s})==len(s)>=2
        assert sum(int(b['n']) for b in s)==int(a['n'])==int(q['n'])
        assert d['host']==q['side']==prior['side'] and d['case']==a['case']
        assert prior['m1']<=float(a['mass_min'])<float(a['mass_max'])<=prior['m2']
        for u,v in [('weighted','unconditional'),('bf','bf'),('parent_ess','n_eff_binary'),
                    ('parent_peak','peak_binary'),('support','support')]:
            same(q[u],a[v])
        same(q['analytic_selected'],e['bf'])
        same(q['support'],int(q['prior_n'])*float(a['support'])/int(a['support_n']))
        for name in ['weighted','control','analytic_all','pool_norm','selection_norm']:
            same(q[name],mean(floats(s,name)))
        val=float(q['weighted'])/f
        corrected=(float(q['weighted'])-float(q['analytic_selected'])+float(q['analytic_all']))/f
        same(corrected,float(q['control'])*float(q['support'])/f)
        y=[z/f for z in floats(s,'weighted')]
        same(mean(y),val)
        comp=stdev(y)/sqrt(len(y))
        eff=float(q['parent_ess']);peak=float(q['parent_peak'])
        x=dict(key=key,case=a['case'],tag=tag,method=q['method'],**prior,
               bf=val,against=1./val,control=corrected,control_over_bf=corrected/val,
               kinematic_all=q['analytic_all'],kinematic_direct=d['bf'],
               ratio_analytic=float(q['analytic_all'])/float(d['bf']),
               original=q['bf'],ell_selected=q['analytic_selected'],
               unconditional=q['weighted'],local_support=q['support'],reps=len(s),
               lo_repeat=min(y),hi_repeat=max(y),sd_mean=comp,
               leave_peak=float(q['leave_largest'])*float(q['support'])/f,
               caution=int(eff<150 or peak>.05 or max(y)/min(y)>1.5 or abs(log(corrected/val))>.15))
        for name in 'n evaluated p_min p50 parent_ess parent_peak top8 corr pool_norm selection_norm relative_sd'.split():
            x[name]=q[name]
        for name in 'neff good n_negligible n_range n_arc energy angular mass05 mass50 mass95 P05 P50 P95 e50 frac50'.split():
            x[name]=a.get(name)
        rows.append(x)
    summary('indi_mass_newton',rows)
    return rows

def contrasts(rows):
    lookup={(r['tag'],r['side']):r for r in rows}
    assert len(lookup)==len(rows)
    combined=[];changes=[]
    for s in ['Ba','Bb']:
        def choose(*tags):
            return next((lookup[t,s] for t in tags if (t,s) in lookup),None)
        core=choose('poolA')
        for t,k in [('gaia','Gaia'),('naco','Gaia + NACO'),('jovian','All'),('plates','Larger NACO error'),
                    ('weighted','Gaia CCD weights'),('early','Shorter period'),('sub','Lower mass')]:
            r=core if t=='jovian' else choose(t+'Q',t+'P')
            if r is None:continue
            alt=choose('poolP') if t=='jovian' else (choose(t+'P') if r['tag'].endswith('Q') else None)
            if alt:
                same(alt['support'],r['support'])
                assert alt['case']==r['case'] and alt['tag']!=r['tag']
            out=dict(label=k,**r)
            if alt:out.update(alternate=alt['tag'],alternate_BF=alt['bf'],
                      alt_ratio=alt['bf']/r['bf'],alt_control=alt['control'],alt_caution=alt['caution'])
            combined.append(out)
        a=[v for v in combined if v['side']==s]
        if len(a)<3:continue
        assert [r['key'] for r in a[:3]]==['gaia','naco','jovian']
        for i,j,label in [(0,1,'NACO given Gaia'),(1,2,'Other images given Gaia + NACO'),(0,2,'All images given Gaia')]:
            l,h=a[i],a[j]
            assert all(l[k]==h[k] for k in ('side','support','n_prior','years','lo','hi','m1','m2'))
            ratio=h['bf']/l['bf'];same(ratio,float(h['unconditional'])/float(l['unconditional']))
            changes.append(dict(label=label,side=s,base=l['tag'],added=h['tag'],bf=ratio,against=1./ratio,
                     control=h['control']/l['control'],noninteracting=float(h['kinematic_all'])/float(l['kinematic_all']),
                     low=h['lo_repeat']/l['hi_repeat'],high=h['hi_repeat']/l['lo_repeat'],
                     caution=max(l['caution'],h['caution'])))
    summary('indi_mass_comparison',combined)
    summary('indi_image_gain',changes)
if __name__=='__main__':contrasts(reference())

