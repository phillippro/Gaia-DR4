"""Which measurement discriminates when the B-A wobble is identical?

Report the null comparisons as well as the host comparison. Keep the
ordinary unrestricted priors separate. Local period ranges are controls.
"""
from robust_summary import *
from field_companion_view import selected
from statistics import mean
import numpy as np
def field(r,k):return float(r[k])
def record(k,v):return dict(zip(k.split(),v))
def summary_stats(rows,fields):
    d={}
    join(d,rows,fields)
    return d
def safe(r):
    return int(field(r,'parent_ess')>=100. and field(r,'parent_peak')<=.05 and field(r,'max_block')<.25)
def logratio(x,y):
    return log(x/y) if abs(y)>0 and abs(x)>0 else float('nan')
cols='key case hd tag interval window'
def alternative():
    tab=stack('tables/mtreuse*csv');rows=[];g0={}
    for (k,c,hd,r),x in group(tab,'key case hd rep').items():
        # Each guide is a complete importance calculation. Pool on
        # the evidence scale, including failed draws in the denominator.
        a=[z for z in x if z['kind']=='grid'];b=[z for z in x if z['kind']=='local']
        by=group(a,'source');total=rest=full=original=size=0.;single=[]
        assert max(floats(a,'validation'))<1.e-5
        for (s,),p in by.items():
            w,=[f for f in p if f['name']=='complete'];v,=[f for f in p if f['name']=='rest']
            check=[t for t in p if t['name']!='complete']
            for z in ['ordinary','value']:assert abs(sum(floats(check,z))-field(w,z))<1.e-8
            assert {t['name'] for t in check if t['name']!='rest'}=={t['name'] for t in b}
            n=int(w['size']);size+=n
            total+=n*field(w,'ordinary');rest+=n*field(v,'ordinary')
            full+=n*field(w,'value');original+=n*field(v,'value')
            single.append(field(v,'value'))
        val=original/size+sum(floats(b,'value'))
        raw=rest/size+sum(floats(b,'ordinary'))
        active=[t for t in a if t['name']=='rest']+b
        eff=min([field(t,'ess') for t in active if field(t,'value')>.01*val],default=0.)
        limit=max([field(t,'peak') for t in active if field(t,'value')>.01*val],default=0.)
        q=dict(key=k,case=c,hd=hd,r=r,nets=len(by),size=size,ordinary_full=total/size,
             ordinary_replaced=raw,common_full=full/size,common_replaced=val,common_rest=original/size,
             min_ess=eff,peak=limit,warning=int(eff<100 or limit>.05),lowest=min(single),highest=max(single))
        rows.append(q);g0[k,c,r]=q
    summary('matched_stellar_controls',rows);summary('matched_stellar_parts',tab)
    return g0
def runs():
    a=[r for r in stack('tables/mtloc*csv') if not r['tag'].startswith('pilot')]
    assert max(floats(a,'match'))<1.e-5 and max(floats(a,'sky'))<1.e-5 and max(floats(a,'noise'))<1.e-5
    assert max(floats(a,'vel'))<.001 and max(abs(v-1.) for v in floats(a,'rate'))<.002
    assert len({(t['window'],t['seed'],t['method']) for t in a})==len(a)
    controls=alternative();raw=[];comparisons=[];cond=[]
    for k,g in sorted(group(a,cols+' rep').items()):
        item=record(cols+' rep',k);y={r['method']:r for r in g}
        z={m:field(v,'BF') for m,v in y.items()}
        m=item['window'];h=item['hd'];key=item['key']
        assert {'A','B','A_raw','plus_scan','plus_Gaia','plus_RV','plus_Hip','plus_c'}<=z.keys()
        b=z['B'];v=z['A'];raw_v=z['A_raw']
        row=dict(item,B0=b,A0=v,BA=b/v,ellBA=log(b/v),raw_A=raw_v,raw_BA=b/raw_v,
                RV_integrated_over_sampled=v/raw_v,source=y['B']['source'],n=y['B']['n'],
                bad_B=1-safe(y['B']),bad_A=1-safe(y['A']),bad_raw=1-safe(y['A_raw']),
                min_eff=min(field(y[k],'parent_ess') for k in ('A','B')),
                largest=max(field(y[k],'parent_peak') for k in ('A','B')))
        for tag in ('Gaia','Hip','scan','c','RV','scan_c','RV_c'):
            value=z['plus_'+tag];row['Bover_'+tag]=b/value
            row['ok_'+tag]=safe(y['plus_'+tag])
        for dest,label in [('A','stellar'),('B','moon')]:
            for col in ('pole3','pole10','high_e','frac13'):row[label+'_'+col]=field(y[dest],col)
        if m=='common':
            o=controls.get((key,item['case'],item['rep']))
            if o:row.update(secondary_A=o['common_replaced'],secondary_BA=b/o['common_replaced'],secondary_warn=o['warning'])
        for tag0 in sorted(x.split('@')[1] for x in z if x.startswith('A@')):
            B1=z['B@'+tag0];A1=z['A@'+tag0]
            comp=dict(item,choice=tag0,B0=B1,A0=A1,BA=B1/A1,ratio_B=B1/b,ratio_A=A1/raw_v,
                  ratio_BA=(B1/b)/(A1/raw_v),working=int(tag0==selected(h)),
                  warn=int(not all(safe(y[s]) for s in ['A@'+tag0,'B@'+tag0,'A_raw','B'])))
            cond.append(comp)
        raw.append(row)
    summary('matched_integrals',a);summary('matched_runs',raw);summary('matched_spectra_runs',cond)
    for k,g in sorted(group(raw,cols).items()):
        if len(g)!=3:continue
        assert len({r['rep'] for r in g})==3
        d=record(cols,k)
        fields=['B0','A0','BA','ellBA','min_eff','largest','raw_A','raw_BA','RV_integrated_over_sampled',
               'secondary_A','secondary_BA','secondary_warn']+[h for h in g[0] if h.startswith(('Bover','stellar','moon','ok_'))]
        for name in fields:
            if len(floats(g,name))<3:continue
            join(d,g,name)
        d.update(repeats=len(g),n=sum(int(r['n']) for r in g),
            B_caution=int(any(r['bad_B'] for r in g) or log(d['B0_hi']/d['B0_lo'])>.32),
            A_caution=int(any(r['bad_A'] for r in g) or log(d['A0_hi']/d['A0_lo'])>.32),
            raw_caution=int(any(r['bad_raw'] for r in g) or log(d['raw_A_hi']/d['raw_A_lo'])>.32))
        d['caution']=max(d['B_caution'],d['A_caution'])
        if 'secondary_A_mid' in d:
            d.update(secondary_ratio=d['secondary_A_mid']/d['A0_mid'],
                corroborated=int(d['secondary_warn_hi']==0 and abs(log(d['secondary_A_mid']/d['A0_mid']))<.25))
        comparisons.append(d)
        if d['window'] in ['common','long','track','q3','exact','focus','mid','late']:
            print(d['key'],d['window'],*(round(d[v+'_mid'],4) for v in ['B0','A0','BA','Bover_Gaia','Bover_RV','Bover_c']),
                 d['caution'],round(d.get('secondary_A_mid',0.),4))
    summary('matched_summary',comparisons)
    velocity=[]
    for k,g in sorted(group(cond,cols+' choice working').items()):
        if len(g)!=3:continue
        d=record(cols+' choice working',k)
        join(d,g,'A0 B0 BA ratio_A ratio_B ratio_BA')
        d.update(caution=int(any(t['warn'] for t in g) or log(d['BA_hi']/d['BA_lo'])>.32))
        velocity.append(d)
    summary('matched_spectra',velocity)
    return comparisons
def attribution(tab):
    s=stack('tables/mtavg_*.csv');q=stack('tables/mtresp_*.csv')
    if not s:return
    compare={(r['key'],r['case'],r['tag'],r['window']):r for r in tab}
    modes=group(q,'seed window')
    out=[]
    for r in s:
        cur=modes[r['seed'],r['window']]
        assert len(set(x['mask'] for x in cur))==len(cur)==16
        assert abs(sum(field(r,k) for k in ('gaia','hip','rv','image_c'))-field(r,'lnBA'))<1.e-7
        if r['hd']!='206893':assert abs(field(r,'image_c'))<1.e-7
    for k,g in sorted(group(s,cols).items()):
        assert len(g)==3
        d=record(cols,k);o=compare[d['key'],d['case'],d['tag'],d['window']]
        d.update(caution=max(o['caution'],int(max(floats(g,'caution')))),B0=o['B0_mid'],A0=o['A0_mid'])
        # Arithmetic means for the log attribution preserve the sum.
        for tag in ('gaia','hip','rv','image_c','lnBA'):
            d[tag]=mean(floats(g,tag))
            join(d,g,tag)
            if tag!='lnBA':join(d,g,' '.join(tag+c for c in ('_first','_last','_min','_max')))
        d.update(geometric_BA=exp(d['lnBA']),min_eff=min(floats(g,'min_parent')),max_weight=max(floats(g,'max_peak')))
        assert abs(d['gaia']+d['hip']+d['rv']+d['image_c']-d['lnBA'])<1.e-8
        out.append(d)
    summary('matched_responses',q);summary('matched_attribution_runs',s);summary('matched_attribution',out)
if __name__=='__main__':attribution(runs())
