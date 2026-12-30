"""Collapse the Gemini checks using one comparative position per night.

All the re-extractions share the same sky measurements. Compute ratios
within a single extraction at a time. Any alternative alignment tied to
the wide vector is a sensitivity check only.
"""
from bright_view import *
import hashlib
N='cold/ao/niri/'
G='cold/data/gemini/'
def infrastructure():
    l=read(G+'niri.csv')
    a=read(G+'niri_checks.csv')
    c=read(G+'census.csv')
    assert len(a)==len(l)==153 and {r['file']for r in a}=={r['file']for r in l}
    assert len(set(r['sha256']for r in a))==len(l)
    for s in c:
        assert s['sha256']==hashlib.sha256((D/G/(s['key']+'.json')).read_bytes()).hexdigest()
    assert len(c)==34 and sum(int(r['objects'])for r in c)==676
    summary('gemini_pointings',c)
    h=read(N+'exposures.csv')
    assert len(h)==142 and all(t['lens']=='IN'for t in h)
    assert all(int(t['B_edge'])>=20 for t in h)
    out=[]
    for key,g in labels(h,'date band' if 'band'in h[0]else 'date filt'):
        q=[r for r in g if float(r['sec'])<9.]
        u=dict(**key,n=len(g),shorter=len(q),long=len(g)-len(q),high=sum(int(v['A_high'])>0 for v in q))
        join(u,q,'A_peak B_snr sky_pa scale offset airmass')
        out.append(u)
    assert sum(s['long']for s in out)==25
    summary('niri_inventory',out)
    x=read(N+'levels.csv')
    assert len(x)==135 and len(group(x,'model date band'))==135
    for (m,),v in group(x,'model').items():
        assert sum(int(s['n'])for s in v)==117
        k=[s for s in v if s['band'].startswith('K')]
        assert len(k)==7 and sum(int(s['n'])for s in k)==68
    e=read(N+'epochs.csv')
    assert len(e)==7 and sum(int(r['n'])for r in e)==68
    assert all(140.<float(r['base_sep'])<180. for r in e)
    summary('niri_epochs',e)
    summary('niri_fits',x)
def bc():
    x=read(N+'fit/bc_held.csv')
    y=stack(N+'fit/bc_fit_*csv')
    a=[];b=[]
    for k,g in labels(x,'source'):
        assert len(g)==8
        v=dict(**k,n=len(g),min_ess=min(floats(g,'ess')))
        quant(v,g,'E N sep pa')
        a.append(v)
    assert len(y)==66 and len(group(y,'mode file'))==66
    for k,g in labels(y,'mode band'):
        v=dict(**k,n=len(g),ok=sum(floats(g,'ok')))
        assert len(g)==(3 if k['band'].startswith('J')else 8)
        join(v,g,'sep dpos axial ratio gain held seeing w ellipt ell0')
        b.append(v)
    summary('niri_bc_prediction',a);summary('niri_bc_fits',y);summary('niri_bc_checks',b)
def comparison(f,k='ln'):
    z={m:avg(v,k) for (m,),v in group(f,'model').items()}
    b=gaps(dict(enumerate(z[m]for m in ('null','A','B','AB'))))
    b['ln_copyBA']=z['copyB']-z['copyA']
    b['BF_copyBA']=exp(b['ln_copyBA'])
    b['null']=z['null'];b['ln_image']=avg(f,'ln0')
    return b
def joint():
    data=stack(N+'joint/joint_n*.csv');d=[r for r in data if r['tag']!='nTry']
    rows=[];raw=[];support=[]
    for ix,g in labels(d,'tag mode code mass low high variant'):
        n=12 if ix['tag'] in ('nFull','nHigh')else 6
        assert len(g)==6*n and len(set(t['seed']for t in g))==n
        by=group(g,'model')
        assert len(by)==6 and all(len(v)==n for v in by.values())
        s=dict(**ix,runs=n,draws=sum(floats(by['null',],'n')),**comparison(g))
        m=by['null',]
        quant(s,m,'period ecc massAb beta width')
        a=comparison(g,'ln8');b=comparison(g,'no_guard')
        for k in ['A0','B0','AB_A','copyBA','mixed']:
            s['guard8_'+k]=a['BF_'+k];s['without_guard_'+k]=b['BF_'+k]
        split=[comparison(h)for tag,h in labels(g,'rep')]
        for k in ['A0','B0','AB_A','copyBA','mixed']:
            x=floats(split,'ln_'+k)
            s['se_'+k]=stdev(x)/sqrt(len(x))
            s['lo_'+k]=exp(min(x));s['hi_'+k]=exp(max(x))
        for (k,),h in by.items():
            r=dict(**ix,model=k,ln=avg(h,'ln'),sd=rms(h,'ln'),qr=max(floats(h,'validation')),
                  ess=min(floats(h,'ess')),parents=min(floats(h,'essOuter')),peak=max(floats(h,'maxWeight')))
            assert r['qr']<1.e-6
            r['warn']=int(r['ess']<200 or r['parents']<200 or r['peak']>.03 or r['sd']>.15)
            alpha=[exp(x-r['ln'])/len(h)for x in floats(h,'ln')]
            assert abs(sum(alpha)-1.)<1.e-7
            r['pooled_draws']=1./sum(w*w/e for w,e in zip(alpha,floats(h,'ess')))
            r['pooled_peak']=max(w*f for w,f in zip(alpha,floats(h,'maxWeight')))
            r['pooled_warn']=int(r['pooled_peak']>.02 or r['pooled_draws']<1000 or r['sd']>.15)
            support.append(r)
        rows.append(s)
    cols='tag mode code mass low high'
    for u,g in labels(rows,cols):
        prev=next(v for v in g if v['variant']=='keck')
        for t in g:
            t['logpred']=t['null']-prev['null']
            t['deltaB']=t['ln_B0']-prev['ln_B0']
            t['deltaAB']=t['ln_AB_A']-prev['ln_AB_A']
            t['deltaMatched']=t['ln_copyBA']-prev['ln_copyBA']
    assert len(rows)==2*12+4*2+2*2+12+2*2 and len(support)==6*len(rows)
    summary('niri_joint',rows);summary('niri_joint_checks',support)
    tests=stack(N+'joint/held_nFull*.csv')+stack(N+'joint/held_nHigh*.csv')
    for ix,g in labels(tests,'tag condition mode date'):
        assert len(g)==12 and len(set(y['seed']for y in g))==12
        r=dict(**ix,logpred_med=median(floats(g,'logpred')))
        stats(r,g,'observed_E observed_N noise rms')
        quant(r,g,'E N dist PA sep')
        r['offE']=r['observed_E']-r['E50'];r['offN']=r['observed_N']-r['N50']
        r['dist_med']=sqrt(r['offE']**2+r['offN']**2)
        raw.append(r)
    assert len(raw)==3*2*7
    summary('niri_holdout',raw)
    check=[]
    for ix,g in labels([s for s in rows if s['tag']in ('nFull','nHigh')and s['mode']=='big'],'variant'):
        assert set(r['tag']for r in g)=={'nFull','nHigh'}
        o,n=sorted(g,key=lambda u:u['tag'])
        w=dict(**ix)
        for term in ('ln_B0','ln_AB_A','ln_A0','ln_copyBA','logpred','period50','massAb50'):
            w[term]=n[term];w['previous_'+term]=o[term];w['change_'+term]=n[term]-o[term]
        check.append(w)
    summary('niri_precision',check)
if __name__=='__main__':
    infrastructure();bc()
    if '--early' not in sys.argv:joint()
