"""Resolve stellar period aliases with independently evaluated orbital integrals.

Every result has its own input data, noise prescription and baseline.
Do not multiply results that share spectra. Numerical repeat ranges are
reported separately from model changes and from posterior intervals.
"""
from robust_summary import *
import numpy as np
from statistics import mean
def ok(x):return 'test' not in x.get('tag','').lower()
def raw(s):return [v for v in stack('tables/'+s+'_*csv') if ok(v)]
def v(r,k):return float(r[k])
def by(n,d):
    a=np.asarray(n);b=np.asarray(d)
    return float(np.sum(a*b)/np.sum(b))
def base_routes():
    routes={}
    for r in read('results/map_routes.csv'):
        key=(r['key'],r['case'],r['rep'])
        assert key not in routes
        routes[key]=(v(r,'BF_B0'),v(r,'BF_AB_A'))
    for r in read('results/hd13724_bridges.csv'):
        if r['setting'].endswith('+all') and r['num']=='b' and r['den']=='n':
            key=('hd13724',r['setting'].split('+')[0],r['rep'])
            assert key not in routes
            routes[key]=(v(r,'odds'),float('nan'))
    return routes
def estimates(b,j,h):
    return dict(B0=b,A0=j,AB_B=h,AB_A=b*h/j,BA=b/j,mixture=b*(1.+h)/(1.+j),closure=log(h/j))
def diagnostic(rs):
    # A mixture of proposals. Sum on the probability scale with the
    # original number of trials including invalid draws in each net.
    n=np.array(floats(rs,'n'))
    den=np.exp([v(x,'denominator' if 'denominator' in x else 'ln_base') for x in rs])
    est=np.array(floats(rs,'bf'))
    f=by(est,n*den)
    a=n*den*est;a/=a.sum()
    peak=0.;eff=0.
    for x,t in zip(rs,a):
        if t>0.:
            peak=max(peak,t*v(x,'peak'));eff+=t**2/v(x,'ess')
    d=dict(ratio=f,ln0=log(by(den,n)),size=int(n.sum()),n=len(n),ess=1./eff,top=peak,
           net=max(a),min_parent=min(floats(rs,'parent_ess')))
    join(d,rs,'bf peak prior_norm parent_peak log_quad')
    return d
def evaluate():
    rates=raw('rvq_rate');bases=raw('rvq_base')
    assert len({(r['seed'],r['link'],r['label']) for r in rates})==len(rates)
    assert len(rates)==len(bases)
    assert max(floats(rates,'rv_err'))<1.e-6 and max(floats(rates,'source_err'))<1.e-5
    base=group(bases,'seed baseline label');prop=group(rates,'seed label')
    for k,rs in prop.items():
        assert {r['link'] for r in rs}=={'A0','AB_B'}
        for row in rs:
            b,=base[k[0],'B' if row['link']=='AB_B' else '0',k[1]]
            assert abs(v(row,'denominator')-v(b,'ln'))<1.e-7
            assert abs(v(row,'numerator')-v(row,'denominator')-log(v(row,'bf')))<1.e-7
    routes=base_routes();rest=raw('abrest_full')+raw('abrest_season')+raw('abrest_drop');top=raw('abtop_full')+raw('abtop_season')+raw('abtop_drop')
    summary('rv_quadrature_draws',rates)
    summary('rv_quadrature_aliases',raw('rvq_alias'));summary('rv_quadrature_original',bases)
    summary('rv_quadrature_remote',top)
    part=group(rest,'seed link label')
    for k,rows in part.items():
        assert len(set(r['band'] for r in rows))==len(rows)
        a,=[x for x in prop[k[0],k[2]] if x['link']==k[1]]
        assert abs(sum(floats(rows,'bf'))/v(a,'bf')-1.)<1.e-8
    ans=[];diag=[];windows=[]
    for token,rr in sorted(group(rates,'key case hd label src').items()):
        key,case,hd,lab,rep=token
        if (key,case,rep) not in routes:continue
        b,direct=routes[key,case,rep]
        item=dict(key=key,case=case,hd=hd,label=lab,src=rep)
        vals={};logbase={}
        for (side,),rs in sorted(group(rr,'link').items()):
            parts=[p for r in rs for p in part[r['seed'],side,lab]]
            gs={'full':rs}
            if parts:gs.update({t[0]:v for t,v in group(parts,'band').items()})
            total=0.
            for band,g in sorted(gs.items()):
                if len(g)!=len(rs):continue
                dd=diagnostic(g)
                diag.append(dict(item,link=side,band=band,**dd))
                vals.setdefault(band,{})[side]=dd
                if band=='full':logbase[side]=dd['ln0']
                else:total+=dd['ratio']
            if parts and abs(total-vals['full'][side]['ratio'])>1.e-8:raise ValueError(token)
        B=b*exp(logbase['AB_B']-logbase['A0'])
        for band,items in sorted(vals.items()):
            low=items['A0'];high=items['AB_B']
            assert low['n']==high['n'] and low['size']==high['size']
            j=low['ratio'];h=high['ratio']
            out=dict(item,band=band,**estimates(B,j,h),nets=low['n'],N=low['size'],
                direct_nominal=direct,den0=logbase['A0'],denB=logbase['AB_B'],
                min_ess=min(low['ess'],high['ess']),min_parent=min(low['min_parent'],high['min_parent']),
                peak=max(low['top'],high['top']),net=max(low['net'],high['net']))
            ans.append(out)
    summary('rv_quadrature_diagnostics',diag);summary('rv_quadrature_sources',ans)
    global_summary(ans,'rv_quadrature')
    return ans
def global_summary(rows,name):
    mixtures=[]
    for tok,g in sorted(group(rows,'key case hd label band').items()):
        count=2 if tok[0]=='hd13724' else 3
        if {int(r['src']) for r in g}!=set(range(count)):continue
        assert len(g)==count
        m={n:g[0][n] for n in ('key','case','hd','label','band')}
        m.update(sources=len(g),N=sum(int(r['N']) for r in g),nets=sum(int(r['nets']) for r in g))
        # Noisy proposals share underlying posterior samples. Use equal
        # weight per independent posterior run and report their range.
        B=median(floats(g,'B0'))
        J=mean(floats(g,'A0'));H=mean(floats(g,'AB_B'))
        m.update(estimates(B,J,H))
        join(m,g,'B0 A0 AB_B AB_A BA mixture closure direct_nominal den0 denB min_ess min_parent peak net indirect AB_local integrated_A indirect_error moon0_valid moon1_valid')
        m.update(warning=int(m['min_ess_lo']<100. or m['peak_hi']>.05 or
            m['AB_A_hi']/m['AB_A_lo']>1.20 or m['A0_hi']/m['A0_lo']>1.35))
        mixtures.append(m)
        if m['band'] in ('full','replaced') and m['label']=='nominal':
            print(name,m['key'],m['case'],*(round(m[k],4) for k in ['A0','AB_B','B0','AB_A','mixture','peak_hi','min_ess_lo','warning']))
    summary(name,mixtures)
def bands(sets):
    table=raw('abbar');nested=raw('abfit')
    summary('orbit_window_samples',nested)
    summary('orbit_window_bridges',table)
    if not table:return
    cuts=group(table,'key case rep band label link')
    allb={};safe={};direct={};inspect=[];parts=[]
    def item(k):
        # Only the production bridge family. Independent retests are
        # preserved in the raw table and audited separately.
        t=[r for r in cuts[k] if r['tag']=='first']
        if t:assert len(t)==1;return t[0]
    for key,case,r,b,l,link in sorted(cuts):
        k=(key,case,r,b)
        if link!='A0':continue
        a=item(k+(l,'A0'));c=item(k+(l,'AB_B'));m=item(k+('nominal','AB_A'))
        if a is None or c is None or m is None:continue
        name=(key,case,r,l)
        prev,=[t for t in sets if (t['key'],t['case'],t['src'],t['label'],t['band'])==name+(b,)]
        # Direct B insertion on the restricted stellar posterior, plus
        # the separate change of nuisance priors on both sides.
        z=exp(v(m,'ell')+v(c,'LnHigh')-v(a,'LnHigh'))
        j=v(a,'contribution');h=v(c,'contribution')
        d=dict(key=key,case=case,hd=a['hd'],label=l,src=r,band=b,**estimates(prev['B0'],j,h),
            integrated_A=j,AB_local=z,indirect=prev['B0']*h/j,indirect_error=log(prev['B0']*h/j)-log(z),
            prior=v(a,'prior'),delta_0=v(a,'dif'),delta_B=v(c,'dif'),rawA0=prev['A0'],rawAB_B=prev['AB_B'],
            overlap=min(v(e,'overlap') for e in [a,c,m]),moon_overlap=v(m,'overlap'),
            min_eff=min(v(e,n) for e in [a,c,m] for n in ['eff_f','eff_r']),
            worst=max(v(e,n) for e in [a,c,m] for n in ['peak_f','peak_r']),
            min_nuisance=min(v(e,n) for e in [a,c] for n in ['bw_f','bw_r']),
            jacerr=max(v(e,'jacerr') for e in (a,c)),
            prior_norm_delta=max(abs(v(e,'prior_check')-1.) for e in (a,c)))
        inspect.append(d)
        allb.setdefault(name,[]).append(d)
    summary('orbit_window_sources',inspect)
    for k,rs in sorted(group(inspect,'key case hd label band').items()):
        x=dict(zip('key case hd label band'.split(),k));x['runs']=len(rs)
        join(x,rs,'A0 AB_B B0 AB_A AB_local indirect_error prior delta_0 delta_B rawA0 rawAB_B overlap moon_overlap min_eff worst min_nuisance jacerr prior_norm_delta')
        if len(rs)!=(2 if k[0]=='hd13724' else 3):continue
        x.update(A0=mean(floats(rs,'A0')),AB_B=mean(floats(rs,'AB_B')),AB_A=median(floats(rs,'AB_local')))
        parts.append(x)
    summary('orbit_windows',parts)
    complete=[]
    for name,rows in sorted(allb.items()):
        s=[x for x in sets if (x['key'],x['case'],x['src'],x['label'])==name]
        complement,=[x for x in s if x['band']=='rest']
        if {x['band'] for x in rows}!={x['band'] for x in s}-{'full','rest'}:continue
        full,=[x for x in s if x['band']=='full']
        j=complement['A0']+sum(floats(rows,'A0'));h=complement['AB_B']+sum(floats(rows,'AB_B'))
        local=(complement['AB_B']*full['B0']+sum(x['A0']*x['AB_local'] for x in rows))/j
        indirect=full['B0']*h/j
        a=dict(complement);a.update(estimates(full['B0'],j,h))
        a.update(band='replaced',rawA0=full['A0'],rawAB_B=full['AB_B'],AB_local=local,
                 indirect=indirect,indirect_error=log(indirect/local),integrated_A=1.-complement['A0']/j,
                 min_ess=min(complement['min_ess'],min(floats(rows,'min_eff'))),
                 peak=max(complement['peak'],max(floats(rows,'worst'))))
        complete.append(a)
    summary('stellar_combined_sources',complete)
    global_summary(complete,'stellar_combined')
if __name__=='__main__':bands(evaluate())
