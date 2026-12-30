"""Held-out A-only astrometry. Summarize one numerical experiment per
system, not a joint test of the 13 stars or of all the model variants.
"""
from robust_summary import *
from statistics import mean
def run(part):
    raw=stack('tables/tqc_sky_*rates.csv')
    calib=stack('tables/tqc_sky_*test.csv')
    metrics=group([v for v in stack('tables/holdGaia_*_scores.csv') if v['model']=='0'],'hd rep prior_mas parallax')
    radii=group([v for v in read('results/summary_power.csv') if float(v['period'])==500.
                   and not int(v['hip']) and float(v['block_mas'])==.03],'id')
    base='held_transfer'
    if part:base='partial_'+base
    if not part:assert len(raw)==13*3*4*64 and len(calib)==13*3*4
    for r in calib:
        assert int(r['n'])==4096 and int(r['n_cal'])==8192
        if r['tag']=='raw':
            k=(r['hd'],r['rep'],r['J'],'free')
            if part and k not in metrics:continue
            s,=metrics[k]
            for t,u in [('peak','peak'),('chi_ref','chi'),('tail','peak_tail'),('cut','peak_cut')]:
                assert abs(float(r[t])-float(s[u]))<.0001,(r[t],s[u],r['hd'])
            r['recovery_check']=1
    n='hd J rep period_days amp'
    for k,g in sorted(group(raw,n).items()):
        a,=[v for v in g if v['tag']=='raw']
        b,=[v for v in g if v['tag']=='series']
        for x in g:
            assert float(x['error'])<.02 and float(x['recover'])<=float(x['det'])
            assert 0.<float(x['info'])<=1.+1.e-7
        for q,t in [('det',''),('recover','_P')]:
            assert abs(float(a[q])-float(b[q])-float(b['paired_new'+t])+float(b['paired_lost'+t]))<1.e-7
    out=[];mix=[];cal=[];agg=[]
    keys='hd J tag period_days amp'
    for k,g in sorted(group(raw,keys).items()):
        if not part:assert len(g)==3
        z=dict(zip(keys.split(),k));z.update(n=len(g),trials=int(g[0]['n']),rank=int(g[0]['rank']))
        for x in 'det recover classify class_A class_B gaussian d50 d05 d95 info paired_new paired_lost paired_new_P paired_lost_P'.split():
            z[x]=mean(floats(g,x))
        join(z,g,'det recover classify')
        # Convert only for scale, at a fixed nominal stellar mass,
        # companion mass and parallax. Neither veto enters this injection.
        m,=radii[z['hd'],]
        factor=float(z['amp'])*.01*(500./float(z['period_days']))**(2./3.)
        z.update(star_MJ=float(m['mA100'])*factor,moon_MJ=float(m['mB100'])*factor)
        z.update(star_13=int(z['star_MJ']<=13.),moon_10pct=int(z['moon_MJ']<=.1*float(m['MB'])))
        z['warn']=int(len(g)<3 or max(z[x+'_hi']-z[x+'_lo']for x in ('det','recover'))>.08)
        out.append(z)
    keys='hd J period_days amp'
    for k,g in sorted(group(out,keys).items()):
        a,=[r for r in g if r['tag']=='raw']
        b,=[r for r in g if r['tag']=='series']
        t=dict(zip(keys.split(),k));t.update(runs=a['n'],flag=max(a['warn'],b['warn']),info=b['info'],
                   star_MJ=a['star_MJ'],moon_MJ=a['moon_MJ'],star_13=a['star_13'],moon_10pct=a['moon_10pct'])
        for q in ('classify','det','recover'):
            t[q]=a[q];t['series_'+q]=b[q];t['gain_'+q]=a[q]-b[q]
        mix.append(t)
    for k,g in sorted(group(calib,'hd J tag').items()):
        t=dict(zip('hd J tag'.split(),k))
        join(t,g,'cut peak tail FP')
        t.update(n=len(g),rank=g[0]['rank'],FP=sum(floats(g,'FP'))/len(g))
        t['flag']=int(len(g)<3 or t['FP']>.016 or t['FP']<.004)
        cal.append(t)
    for k,g in sorted(group(mix,'J period_days amp').items()):
        if not part:assert len(g)==13
        t=dict(zip('J period_days amp'.split(),k))
        join(t,g,'classify det recover series_classify series_det series_recover gain_classify gain_det gain_recover info')
        t.update(systems=len(g),warn=sum(a['flag']for a in g),both=sum(a['star_13']*a['moon_10pct'] for a in g))
        agg.append(t)
    summary(base+'_validation',calib);summary(base+'_calibration',cal);summary(base+'_rates',out)
    summary(base,mix);summary(base+'_periods',agg)
if __name__=='__main__':run('--part' in sys.argv)

