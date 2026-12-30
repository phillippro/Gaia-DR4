"""Combine independent fits of the new calibrations and conditional intervals.

Pure CSV reader. Report empirical numerical scatter, overlaps and clear
failure flags. The extrema across runs are not statistical intervals on
unknown physical parameters. No votes for duplicated observing epochs.
"""
from pathlib import Path
from collections import defaultdict
from math import log,exp,expm1,log1p,isfinite,sqrt
from statistics import median
import sys,csv
D=Path(__file__).resolve().parents[1]
R=D/'results'
def read(path):
    with (D/path).open() as f:return list(csv.DictReader(f))
def stack(mask):
    return [r for path in sorted(D.glob(mask)) for r in read(path)]
def group(rows,cols):
    groups=defaultdict(list)
    for r in rows:groups[tuple(r[k] for k in cols.split())].append(r)
    return groups
def floats(g,k):
    return [float(r[k]) for r in g if r.get(k,'')!='' and isfinite(float(r[k]))]
def join(row,g,src,stats=(min,median,max),dst=('lo','mid','hi')):
    for key in src.split():
        a=floats(g,key)
        if not a:continue
        for tag,fn in zip(dst,stats):row[key+('_'+tag if tag else '')]=fn(a)
    return row
def lse(x):
    m=max(x);return m+log(sum(exp(u-m) for u in x))
def clean(v):
    if isinstance(v,float):return '%.12g'%v if isfinite(v) else ''
    return v
def summary(fn,rows):
    if not rows:return
    with (R/(fn+'.csv')).open('w') as f:
        cols=list(dict.fromkeys(k for r in rows for k in r))
        w=csv.DictWriter(f,cols);w.writeheader()
        for v in rows:w.writerow({k:clean(q) for k,q in v.items()})
    print(fn,len(rows))
def gaps(z):
    o={k:z[k]-z[0] for k in z}
    a=dict(A0=o[1],B0=o[2],AB0=o[3],BA=o[2]-o[1],AB_A=o[3]-o[1],
           mixed=lse([o[2],o[3]])-lse([0.,o[1]]))
    if 4 in z:a.update(AA0=o[4],AB_AA=o[3]-o[4])
    return {'ln_'+k:v for k,v in a.items()}|{'BF_'+k:exp(v) for k,v in a.items()}
def replacement():
    r=stack('tables/replacement_*_??.csv')
    out=[]
    for v,g in group(r,'hd noise method case').items():
        h={int(z['slot']):z for z in g};assert len(g)==7
        z={i:float(s['logz']) for i,s in h.items()}
        o=dict(hd=v[0],noise=v[1],method=v[2],calibration=v[3],logz0=z[0],
            ESS_min=min(floats(g,'ess')),max_weight=max(floats(g,'maxweight')),
            update_ok=all(r['eligible']!='0' for r in g),
            spread=max(floats(g,'spread')),p277=h[2]['near277'],p500=h[2]['peak'],
            BF_fixed277=exp(z[5]-z[0]),BF_470to540=exp(z[6]-z[0]),**gaps(z))
        if v[2]=='kepler':
            for j in range(1,4):
                delta=gaps({i:float(u['z'+str(j)]) for i,u in h.items()})
                o['B0_run%d'%j]=delta['BF_B0']
        o.update({k:h[2][k] for k in ['mass16','mass50','mass84','mass95','period16','period50','period84']})
        out.append(o)
    summary('replacement',out)
def cells():
    r=stack('tables/cells_???.csv')
    grouped='hd case baseline cell lowP highP lowF highF';out=[]
    for key,g in group(r,grouped).items():
        a=dict(zip(grouped.split(),key));a.update(n=len(g),prior=g[0]['prior'])
        assert len(g)==len(set(y['rep'] for y in g))<=3
        join(a,g,'ln_cell post')
        join(a,g,'overlap min_effective ess_rev',[min],['min'])
        join(a,g,'safe alpha50 K50 m50 m95 f95',[median],['mid'])
        if 'ln_cell_mid' in a:
            a.update(BF=exp(a['ln_cell_mid']),spread=a['ln_cell_hi']-a['ln_cell_lo'])
        ok=sum(x['usable']=='1' for x in g)
        a.update(n_good=ok,supported=int(ok==3 and a['spread']<.4))
        out.append(a)
    summary('relative_mass',out)
    v=stack('tables/cellscheck_???.csv')
    grid=[]
    for key,g in group(v,'hd case baseline').items():
        x=dict(zip(['hd','case','baseline'],key));x['n']=len(g)
        join(x,g,'logBF ln_integral delta');x.update(BF=exp(x['logBF_mid']),
          bad_prior=max(floats(g,'unsupported')),least_cells=min(floats(g,'valid')))
        grid.append(x)
    summary('relative_check',grid)
def boxes():
    out=[];cols='hd case baseline scale cell lo hi lowP highP'
    for key,g in group(stack('tables/boxes_main_???.csv'),cols).items():
        a=dict(zip(cols.split(),key));a['n']=len(g)
        assert len(set(t['rep'] for t in g))==len(g)<=3
        join(a,g,'lnBF');join(a,g,'ess ess_parent',[min],['min'])
        join(a,g,'null_error log_se max_weight max_parent near_boundary',[max],['max'])
        assert a['null_error_max']<1.e-5
        a.update(BF=exp(a['lnBF_mid']),spread=a['lnBF_hi']-a['lnBF_lo'])
        a['n_good']=sum(z['supported']=='1' for z in g)
        a['supported']=int(a['n_good']==3 and a['spread']<.4)
        out.append(a)
    summary('physical_boxes',out)
def mass():
    cols='case band j pmin pmax prior lo hi';o=[]
    for key,g in group(stack('tables/mass_result_*_??.csv'),cols).items():
        a=dict(zip(cols.split(),key));a.update(n=len(g))
        assert len(g)==len(set(t['rep'] for t in g))<=3
        join(a,g,'ln_bar ln_nested mass95')
        join(a,g,'ess overlap bar_size',[min],['min'])
        join(a,g,'mass05 mass16 mass50 mass84 mass90 mass99 period50 K50 K95 alpha50 alpha95 stable frac_gt_10pct frac_above_1 frac_above_04 post',[median],['mid'])
        if 'ln_bar_mid' in a:
            a.update(BF=exp(a['ln_bar_mid']),spread=a['ln_bar_hi']-a['ln_bar_lo'])
            assert a['frac_gt_10pct_mid']<.15
        a['n_good']=sum(q['usable']=='1' for q in g)
        a['supported']=int(a['n_good']==3 and a.get('spread',1.)<.35)
        o.append(a)
    summary('physical_intervals',o)
def poles():
    out=[]
    for key,g in group(stack('tables/poles_??.csv'),'k group preset').items():
        if len(g)!=4:continue
        h={v['mask']:v for v in g};z=h['0'];a=h['15']
        out.append(dict(hd=key[0],group=key[1],preset=key[2],runs=a['nrep'],
                    lnB_A=a['lnB_vs_mask'],lnB0=z['ln_vs_null'],lnA0=a['ln_vs_null'],
                    BF_B0=exp(float(z['ln_vs_null'])),BF_BA=exp(float(a['lnB_vs_mask'])),
                    Gaia_only=h['1']['lnB_vs_mask'],RV_only=h['4']['lnB_vs_mask'],A_polar=a['p_lt1deg'],
                    B_polar=z['p_lt1deg'],B_m=z['mB50'],A_m=a['mA50'],B_alpha=z['alpha50'],A_alpha=a['alpha50'],
                    A_K=a['K50'],B_K=z['K50'],A_13=a['weight_13'],worst_spread=max(floats(g,'spread')),
                    min_ess=min(floats(g,'ess'))))
    summary('attribution',out)
def stellar():
    if not (D/'tables/stellar_runs.csv').exists():return
    a=read('tables/stellar_runs.csv')
    out=[]
    for key,g in group(a,'i extraction noise drop epoch').items():
        b={x['key']:x for x in g}
        row=dict(zip('i extraction noise drop epoch'.split(),key))
        for k in ['none','c','yr','lit']:
            if k not in b:continue
            v=b[k];row[k+'_lnZ']=float(v['lnZ'])
            row[k+'_mb']=v['mb50'];row[k+'_sigma']=v['nominal']
        for k in ['c','yr','lit']:
            if k not in b:continue
            row[k+'0']=row[k+'_lnZ']-row['none_lnZ']
            if k!='c':row['c_'+k]=row['c_lnZ']-row[k+'_lnZ']
        row.update({t:b['c'][t] for t in ['K50','p16','p50','p84','e50','m50']})
        row.update(min_ess=min(floats(g,'ess')),max_spread=max(floats(g,'spread')))
        out.append(row)
    summary('gl_primary',out)
def saveall():
    for fn in [replacement,cells,boxes,mass,poles,stellar]:fn()
if __name__=='__main__':saveall()

