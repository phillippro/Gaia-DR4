"""Recovered evidence against an additional A orbit, integrating all periods.

Integrate the stellar planet with 0 and B posterior states. Keep all
independent pilot labels, excluding them from all reported estimates.
The same posterior particles can occur in multiple scrambled nets. Report
repeat ranges, including the individual net with the largest influence.
"""
from robust_summary import *
import numpy as np
def test(label):return 'test' in label.lower()
def diag():
    raw=stack('tables/valias_scan_*.csv');orb=stack('tables/valias_orbit_*.csv')
    summary('stellar_modes',orb)
    summary('stellar_scans',raw)
    rows=[]
    for k,g in sorted(group(raw,'key case hd j trial tau').items()):
        peaks=[r for r in g if int(r['rank'])==1]
        assert len({x['rep'] for x in peaks})==len(peaks)
        d=dict(zip('key case hd j trial tau'.split(),k))
        d.update(count=len(peaks),max_error=max(floats(g,'error')))
        join(d,peaks,'p peak marginal K ess largest fraction')
        sel=[r for r in g if int(r['isref'])==1]
        if sel:
            for col in ['peak','p','K','phase','ess']:
                d['ref_'+col]=median(floats(sel,col))
        rows.append(d)
    summary('stellar_scan_checks',rows)
def analyze():
    table=stack('tables/visum_*csv')
    for name in ['vibins','vipeak','viblock']:summary('stellar_'+name[2:],stack('tables/'+name+'_*csv'))
    seeds=group(table,'seed')
    for k,rs in seeds.items():
        assert len(rs)==2 and {r['link'] for r in rs}=={'A0','AB_B'}
        for col in 'key case src rep label N'.split():assert len({r[col] for r in rs})==1
    assert max(floats(table,'rv_error'))<1.e-6
    summary('stellar_integral',table)
    old=group(read('results/map_links.csv'),'key case link')
    routes=group(read('results/map_routes.csv'),'key case rep')
    out=[];path=[];mix=[]
    for k,g in sorted(group([r for r in table if not test(r['label'])],'key case hd').items()):
        token=k[:2]
        if token+('B0',) not in old:continue
        b=dict(zip('key case hd'.split(),k))
        local=[]
        for _,v in sorted(group(g,'seed').items()):
            a,c=sorted(v,key=lambda h:h['link'])
            assert a['link']=='A0'
            base,=routes[token+(a['src'],)]
            j,h=map(float,(a['ratio'],c['ratio']))
            B=float(base['BF_B0'])
            local.append(dict(b,seed=a['seed'],src=a['src'],rep=a['rep'],label=a['label'],N=a['N'],
                 A0=j,AB_B=h,B0=B,AB_A=B*h/j,BA=B/j,mixture=B*(1.+h)/(1.+j),AB_A_direct=base['BF_AB_A'],
                 min_ess=min(floats(v,'ess')),min_parent=min(floats(v,'parent_ess')),
                 worst=max(floats(v,'peak')),worst_parent=max(floats(v,'parent_peak')),
                 prior_norm=a['prior_norm'],gap=float(c['ln'])-float(a['ln'])))
        path+=local
        if not {a['src'] for a in local}>={'0','1','2'}:continue
        center={}
        for (name,),rs in sorted(group(g,'link').items()):
            link,=old[token+(name,)]
            N=sum(int(x['N']) for x in rs)
            # Compute arithmetic mean in probability, equal net effort
            # per proposal family after checking all three endpoint sets.
            estim=np.array(floats(rs,'ratio'));weight=np.array(floats(rs,'N'));weight/=weight.sum()
            avg=estim@weight;center[name]=avg
            influence=estim*weight/avg
            vals=group(rs,'src')
            subs=[np.average(floats(v,'ratio'),weights=floats(v,'N')) for v in vals.values()]
            d=dict(b,link=name,labels=' '.join(sorted({x['label'] for x in rs})),n=len(rs),N=N,
                   BF=avg,source_lo=min(subs),source_hi=max(subs),largest_net=max(influence),
                   largest_point=max(influence*np.array(floats(rs,'peak'))),BAR=link['BF'],
                   BAR_gap=log(avg)-float(link['bridge_mid']))
            join(d,rs,'ratio ess peak parent_ess parent_peak halves prior_norm K50 alpha50')
            out.append(d)
        br,=old[token+('B0',)];b2,=old[token+('AB_A',)]
        BF=float(br['BF']);J=center['A0'];H=center['AB_B']
        m=dict(b,labels=' '.join(sorted({x['label'] for x in g})),n=len(local),
               count_per_side=sum(int(a['N']) for a in local),A0=J,AB_B=H,B0=BF,AB_A=BF*H/J,
               mixture=BF*(1.+H)/(1.+J),BA=BF/J,AB_A_direct=b2['BF'],log_diff=log(BF*H/J)-log(float(b2['BF'])))
        join(m,local,'A0 AB_B B0 AB_A BA mixture prior_norm worst min_ess worst_parent min_parent gap')
        m['bound_low']=min(m['B0'],m['AB_A'])
        m['bound_high']=max(m['B0'],m['AB_A'])
        m['combined_lo']=min(float(br['BF_lo']),float(b2['BF_lo']),m['AB_A_lo'])
        m['combined_hi']=max(float(br['BF_hi']),float(b2['BF_hi']),m['AB_A_hi'])
        mix.append(m)
    summary('stellar_proposals',path);summary('stellar_edges',out);summary('stellar_marginalized',mix)
if __name__=='__main__':diag();analyze()
