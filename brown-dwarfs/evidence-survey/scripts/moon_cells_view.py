"""Direct companion integrals and independent spectra.

Every parent is a fit with or without an additional A planet. Only match
integrals from the same draw family. The mass/period support is reported
as a diagnostic, never divided out to boost a Bayes factor.
"""
from robust_summary import *
from field_companion_view import selected
def number(r,k):return float(r[k])
def rec(cols,x):return dict(zip(cols.split(),x))
def aggregate(rows,col,fields):
    result=[]
    for v,g in sorted(group(rows,col).items()):
        assert len(set(r['rep'] for r in g))==len(g)==3
        d=rec(col,v)
        d.update(reps=len(g),N=sum(floats(g,'n')),working=int(d['velocity']==selected(d['hd'])))
        join(d,g,'BF eff0 ess peak parent_ess '+fields)
        d['spread']=log(d['BF_hi']/d['BF_lo']) if d['BF_lo']>0 else ''
        d['warn']=int(d['parent_ess_lo']<100. or d['peak_hi']>.05 or
            d.get('parent_peak_hi',0.)>.05 or d['spread']=='' or d['spread']>.32)
        result.append(d)
    return result
def combos(tab):
    # A common B hypothesis, evaluated with the A nuisance absent and
    # present. Any proper mixture of these priors has BF in this envelope.
    columns='key case hd tag velocity kind mlo mhi plo phi'
    out=[]
    for v,g in sorted(group(tab,columns).items()):
        a={r['link']:r for r in g}
        assert set(a)=={'B0','AB_A'}
        r,s=a['B0'],a['AB_A']
        d=rec(columns,v)
        d.update(B0=r['BF_mid'],AB_A=s['BF_mid'],lo=min(t['BF_lo'] for t in g),
                 hi=max(t['BF_hi'] for t in g),working=r['working'],
                 support_lo=min(t['support_lo'] for t in g),support_hi=max(t['support_hi'] for t in g),
                 max_weight=max(t['parent_peak_hi'] for t in g),min_eff=min(t['parent_ess_lo'] for t in g),
                 warn=max(t['warn'] for t in g))
        d.update(eligible=int(not d['warn'] and d['support_lo']>.9))
        d.update(null_factor=1./d['hi'] if d['eligible'] else '',signal_factor=d['lo'] if d['eligible'] else '')
        out.append(d)
    summary('mass_period_envelope',out)
    # A multiplicative comparison within a cell. The additional spectra
    # describe one alternative calibration at a time, on top of the sky.
    ref={tuple(t[k] for k in columns.split() if k!='velocity'):t for t in out if t['velocity']=='sky'}
    ans=[]
    for r in out:
        if not r['working']:continue
        s=ref[tuple(r[k] for k in columns.split() if k!='velocity')]
        t=dict(r,sky_B0=s['B0'],sky_AB_A=s['AB_A'],sky_warn=s['warn'])
        for k in ('B0','AB_A'):t['spectral_multiplier_'+k]=r[k]/s[k] if s[k]>0 else ''
        ans.append(t)
    summary('mass_period',ans)
    for k,s in sorted(group(ans,'key case tag').items()):
        cells=[r for r in s if r['kind']=='physical' and r['eligible']]
        full,=[r for r in s if r['kind']=='complete']
        print(k,round(full['B0'],4),round(full['AB_A'],4),len(cells),end=' ')
        for r in sorted(cells,key=lambda v:v['hi'])[:1]+sorted(cells,key=lambda v:-v['lo'])[:1]:
            print('/'.join(str(r[c]) for c in ['mlo','mhi','plo','phi']),round(r['lo'],2),round(r['hi'],2),end=' ')
        print()
def main():
    rows=[r for r in stack('tables/mcell_*csv') if not int(r['test'])]
    parameters=[r for r in stack('tables/mquant_*csv') if not int(r['test'])]
    assert rows and max(floats(rows,'check'))<.001
    cols='key case hd tag link'
    terms='seed velocity'
    totals=group(parameters,terms);prior=group([v for v in stack('tables/msum_*.csv') if v['band']=='all'],'seed')
    for k,rs in group(rows,terms).items():
        assert len(rs)==106
        qs=[r for r in rs if r['kind']=='fraction']
        assert len(qs)==6
        ref,=[r for r in rs if r['kind']=='complete']
        weights=[log(number(r,'mhi')/number(r,'mlo'))/log(100.) for r in qs]
        assert abs(sum(weights)-1.)<1.e-10
        bf=sum(w*number(r,'BF') for w,r in zip(weights,qs))
        p,=[v for v in totals[k] if v['law']=='log']
        assert abs(bf-number(ref,'BF'))<1.e-9 and abs(bf-number(p,'BF'))<1.e-9
        if ref['velocity']=='sky':
            base,=prior[ref['seed'],]
            assert base['link']==ref['link'] and base['src']==ref['src']
            assert abs(bf-number(base,'IS'))<1.e-8
        assert len(totals[k])==3
    agg=aggregate(rows,cols+' velocity kind mlo mhi plo phi','support parent_peak n_used')
    pars=aggregate(parameters,cols+' velocity law',' '.join(z+c for z in ['P','q','e','mass','alpha','K'] for c in ('05','16','50','84','95','99')))
    summary('moon_prior_velocity',pars);summary('moon_cell_integrals',agg)
    combos(agg)
if __name__=='__main__':main()
