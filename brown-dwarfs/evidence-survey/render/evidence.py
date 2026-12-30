"""Shared figures and report values. Inputs are the checked CSV tables only."""
import csv,math,collections,statistics,io,json,hashlib
from functools import lru_cache
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'results'
@lru_cache(None)
def load(k):
    p=ROOT/k if '/' in k else R/(k+'.csv')
    with open(p,encoding='utf-8') as f:return list(csv.DictReader(f))
def f(r,k):return float(r[k])
def get(k,**kw):
    return [r for r in load(k) if all(r[n]==str(v) for n,v in kw.items())]
def one(k,**kw):
    rows=get(k,**kw);assert len(rows)==1,(k,kw,len(rows));return rows[0]
def floatkey(r,k):return float(r[k]) if r.get(k) not in ('',None) else None
def numbers(r,keys):return {k:floatkey(r,k) for k in keys.split()}
def digits(v,n=2):return format(v,'.%df'%n) if v is not None else '—'
def odds(v):
    if v is None:return '—'
    if v>1000:return f'{v:,.0f}'
    if v>10:return f'{v:.1f}'
    if v<.01:return f'{v:.2g}'
    return f'{v:.3f}'
def coverage():
    data=[r.copy() for r in load('overview')]
    inputs={r['id']:r for r in load('all_targets')}
    for a in data:
        for k in ('A0','B0','AB_A','ref_B0','ref_AB_A'):
            a[k]=floatkey(a,k)
        for k in ('Gaia_A','Gaia_B'):a[k]=int(a[k])
        if a['id'] in inputs:
            r=inputs[a['id']]
            a['input']={name:r[name] for name in ['nB','nC','GaiaC','RVA','RVB','RVd','HipA','baseline','group']}
            a['baseline']=r['baseline']
        else:a['input']={}
        a['index']=data.index(a)
    return data
NAMES={'rawunionSpline':'Joint spectrum','rawunion90':'Empirical template','rawunionBT':'Synthetic template'}
def full_law(tab,tag):
    items=[a for a in get(tab,data=tag) if a['law'].count('+')==6]
    assert len(items)==1
    return items[0]
def cd():
    out=[]
    for k,name in NAMES.items():
        o=full_law('cd24_odds',k);p=full_law('cd24_posterior',k)
        q=get('cd24_density',data=k)
        bins=[[round(math.sqrt(f(r,'lo')*f(r,'hi')),5),f(r,'prob'),f(r,'smoothed')] for r in q if r['law'].count('+')==6]
        assert abs(sum(row[1] for row in bins)-1.)<1.e-6
        rel=one('cd_angular',data=k.replace('union','seg'),n=7)
        a=dict(name=name,key=k,**numbers(o,'BF_A0 BF_B0 BF_AB_A BF_BA BF_mixed BF_mixed_min BF_mixed_max ln_mixed'),
            **numbers(p,'Pb16 Pb50 Pb84 Pb05 Pb95 Kb50 Kb16 Kb84 ms05 ms16 ms50 ms84 ms95 alphaB16 alphaB50 alphaB84 eb50 focus alias110 within_5d ESS'),
            **numbers(rel,'ln_Gaia ln_images ln_sky sky_factor'),bins=bins)
        assert abs(math.log(a['BF_mixed'])-f(p,'lnB'))<1.e-5
        assert abs(a['BF_mixed']-(a['BF_B0']+a['BF_A0']*a['BF_AB_A'])/(1+a['BF_A0']))<1.e-5
        out.append(a)
    return out
def held():
    q=[a for a in get('cd_seasons',data='rawsegSpline',n_law=7,priorA='0.5') if 'Blind' in a['test_included']]
    assert len(q)==3 and sum(int(a['n_held']) for a in q)==22
    return [{**numbers(a,'held_L held_factor train_L full_L lo hi'),'fold':int(a['omitted']),'n':int(a['n_held'])} for a in q]
def rv():
    a=get('spectral/basis/spline_nights.csv',tag='segSpline')
    assert len(a)==22
    return [dict(date=r['date'],**numbers(r,'bjd velocity sd')) for r in a]
def hd():
    order=['base','segment_470_540','fixed277'];rows=[]
    for k,label in zip(order,['Broad search','470–540 d','277.59 d']):
        a=one('localized',band=k)
        b=dict(name=label,**numbers(a,'BF_B0 BF_BA ln_BA ln_A0 ln_B0 Gaia_share Hip_share RV_share c_share ln_BA_min ln_BA_max B_B50 B_A50 B_P50'))
        assert abs(sum(b[j+'_share'] for j in ['Gaia','Hip','RV','c'])-b['ln_BA'])<1.e-6
        rows.append(b)
    return rows
def forecasts():
    rows=[]
    for r in load('design_refine_summary'):
        k=['formal','sd','B_FP1_mid','B_TP1_mid','B_TP1_lo','B_TP1_hi','peak_FP1_mid','peak_TP1_mid','peak_TP1_lo','peak_TP1_hi']
        a=dict(dates=r['dates'].split(),images=r['images'].split(),**numbers(r,' '.join(k)))
        assert len(a['dates'])==6 and len(a['images']) in (0,2)
        rows.append(a)
    return sorted(rows,key=lambda r:(r['formal'],-r['sd'] if r['sd']>0 else -1))
def dates():
    a=load('spectral/design_dates.csv')
    return {r['date']:dict(utc=r['utc'][11:16],**numbers(r,'worst_alt worst_sun moon_sep_min berv')) for r in a}
def priors():
    return [dict(name=t['name'],odds=t['BF_mixed'],**{str(k):k*t['BF_mixed']/(1-k+k*t['BF_mixed']) for k in [.001,.01,.1,.5]}) for t in cd()]
def payload():
    return dict(survey=coverage(),cd=cd(),held=held(),rv=rv(),hd=hd(),forecast=forecasts(),calendar=dates(),prior=priors())
if __name__=='__main__':
    result=payload();s=json.dumps(result,allow_nan=False)
    print([(k,len(v)) for k,v in result.items()],len(s))

