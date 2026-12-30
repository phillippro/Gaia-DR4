"""Resolved spectrum and satellite prior updates on the sky-field fits.

All ratios use the baseline fitted to those same fields. A velocity
likelihood and a prior change are both evaluated on joint posterior
draws. A velocity correction can be close to unity despite the existence
of measurable orbital velocities on the wide orbit.
"""
from robust_summary import *
def inputs(code):
    return [r for r in stack('tables/fldrv_'+code+'_*csv') if 'test' not in r['tag']]
def parse_keys(cols,vals):return dict(zip(cols.split(),vals))
def num(row,key):return float(row[key])
def selected(hd):
    return {'206893':'HK_source_1_B_0','72946':'H_source_1','4747':'catalog_1000','984':'catalog_1000'}.get(hd,'sky')
def estimates(o,changes):
    a,b,c,d=changes
    A=num(o,'BF_A0')*exp(b-a)
    B=num(o,'BF_B0')*exp(c-a)
    H=num(o,'BF_AB_A')*exp(d-b)
    return dict(A0=A,B0=B,AB_A=H,mixture=(B+A*H)/(1.+A),
                low=min(B,H),high=max(B,H),delta_A=b-a,delta_B=c-a,delta_AB_A=d-b)
def run():
    paths=group(read('results/map_routes.csv'),'key case rep')
    odds=inputs('edges');prior=inputs('prior');bins=inputs('fraction');phot=inputs('spectra')
    assert max(floats(odds,'check'))<.001 and len(odds)>0
    assert len({(r['seed'],r['kind']) for r in odds})==len(odds)
    for tok,g in group(bins,'seed kind').items():
        assert len(g)==6
        for n in ['probability','prior_fraction']:assert abs(sum(floats(g,n))-1.)<1.e-6
    rows=[];shapes=[];cells=[];out=[];par=[]
    gcols='key case rep hd tag kind'
    part=group(prior,gcols);groups=group(bins,gcols)
    for tok,g in sorted(group(odds,gcols).items()):
        if len(g)!=4 or tok[:3] not in paths:continue
        assert {r['j'] for r in g}==set('0123')
        p,=paths[tok[:3]]
        v=[num(r,'ln') for r in sorted(g,key=lambda x:x['j'])]
        q=estimates(p,v)
        core=parse_keys(gcols,tok)
        core.update(working=int(tok[-1]==selected(tok[3])))
        item=dict(core,**q,min_ess=min(floats(g,'ess')),peak=max(floats(g,'max_weight')),err=max(floats(g,'check')))
        rows.append(item)
        for (label,),alt in group(part[tok],'prior').items():
            assert len(alt)==2 and {r['j'] for r in alt}=={'2','3'}
            dm=sorted(alt,key=lambda x:x['j'])
            val=estimates(p,v[:2]+[num(e,'delta') for e in dm])
            if label=='uniform_log':
                assert max(abs(q[n]-val[n]) for n in q)<1.e-7
            new=dict(core,prior=label,**val,min_ess=min(floats(alt,'ess')),peak=max(floats(alt,'max_weight')))
            for i,r in enumerate(dm):
                for name in ('m05','m50','m95','m99','alpha50','alpha95','K50','K95','p50','e50','q95','focus','near277'):
                    if 'B_'+name in r:new[('AB_' if i else 'B_')+name]=r['B_'+name]
            shapes.append(new)
        for (lo,hi),cell in group(groups[tok],'lo hi').items():
            assert len(cell)==2 and {r['j'] for r in cell}=={'2','3'}
            a,b=sorted(cell,key=lambda x:x['j'])
            z=estimates(p,v[:2]+[num(e,'delta') for e in [a,b]])
            weak=min(floats(cell,'ess'))<100 or max(floats(cell,'largest'))>.05
            cells.append(dict(core,lo=float(lo),hi=float(hi),weight=float(a['prior_fraction']),
                posterior_B=a['probability'],posterior_AB=b['probability'],**z,weak=int(weak),
                min_ess=min(floats(cell,'ess')),peak=max(floats(cell,'largest'))))
    for tok,group0 in group(cells,gcols).items():
        total,=[r for r in rows if list(tok)==[r[n] for n in gcols.split()]]
        for lab in ['B0','AB_A','mixture']:
            assert abs(sum(r['weight']*r[lab] for r in group0)-total[lab])<2.e-7
    for tag,rr,extra,fields in [
        ('velocity',rows,'','err'),('priors',shapes,'prior',
         'B_m05 B_m50 B_m95 B_m99 B_alpha50 B_alpha95 B_K50 B_K95 B_p50 B_q95 B_focus B_near277 AB_m50 AB_m95 AB_alpha95 AB_K95 AB_p50 AB_q95 AB_focus AB_near277'),
         ('cells',cells,'lo hi','weight posterior_B posterior_AB weak')]:
        cols='key case hd tag kind working '+extra
        dest=[]
        for tok,g in sorted(group(rr,cols).items()):
            if len(g)<3:continue
            assert len(g)==3
            m=parse_keys(cols,tok)
            join(m,g,'B0 AB_A A0 mixture low high delta_A delta_B delta_AB_A min_ess peak '+fields)
            m.update(B0_factor=exp(m['delta_B_mid']),AB_A_factor=exp(m['delta_AB_A_mid']),
                     warning=int(m['min_ess_lo']<100 or m['peak_hi']>.05 or
                                 m['B0_hi']>1.2*m['B0_lo'] or m['AB_A_hi']>1.2*m['AB_A_lo']))
            dest.append(m)
            if m['working'] and (tag=='velocity' or tag=='priors' and m['prior']=='uniform_log'):
                if tag=='velocity':
                    print(m['key'],m['case'],m['kind'],*(round(m[k],5) for k in ['B0_factor','AB_A_factor','B0_mid','AB_A_mid']))
                else:print('conditional',m['hd'],*[round(m[k],4) for k in ['B_m95_mid','AB_m95_mid','B_alpha95_mid','B_focus_mid']])
        summary('sky_'+tag+'_repeats',rr)
        summary('sky_'+tag,dest)
    summary('sky_velocity_data',odds)
    summary('sky_velocity_predictions',phot)
if __name__=='__main__':run()
