"""Compress the known-track classification exercise. The unit of amplitude
is microarcseconds. A reference mass outside the search is only a scale."""
from robust_summary import *
def combine():
    rows=stack('tables/comp_power_full_*.csv')
    light=stack('tables/comp_power_short_*.csv')
    targets=read('results/all_targets.csv')
    names={r['id']:r for r in targets}
    assert len(rows)==6069 and {r['key'] for r in rows}==set(names)
    cols='key period hip block_mas'
    a=group(rows,cols);b=group(light,cols)
    assert len(b)==len(a)*2/17
    output=[];check=[]
    for k,g in a.items():
        id,P,hip,bg=k
        h={r['mode']:r for r in g}
        assert len(h)==len(g)==7 and all(int(r['n'])==4096 for r in g)
        x=h['raw']
        assert abs(float(x['fraction50'])-1.)<1.e-9
        assert int(x['rank'])==int(x['N'])
        nameset=names[id]
        r=dict(id=id,name=nameset['name'],period=float(P),hip=int(hip),block_mas=float(bg),
            nGaia=x['N'],nHip=x['nhip'],n=x['n'],MA=x['MA'],MB=x['MB'],parallax=x['parallax'],
            mA100=x['mA100'],mB100=x['mB100'],max_se=max(floats(g,'acc100_se')))
        for mode,t in h.items():
            for y,s in [('rank','rank'),('acc30','acc30'),('acc50','acc50'),('acc100','acc100'),('acc150','acc150'),
                        ('power100','power100'),('fraction50','retained'),('mean_ratio','avg_info'),('amp95','amp95'),
                        ('mB95','mB95'),('mA95','mA95')]:
                r[mode+'_'+s]=float(t[y]) if t[y] else ''
        assert r['single_rank']==6 and (r['single_acc100']==.5 if not int(hip) else True)
        for t in h:
            assert r[t+'_acc100']<=r['raw_acc100']+1.e-10
        r['accuracy_gain']=r['raw_acc100']-r['single_acc100']
        r['gain_over_series']=r['raw_acc100']-r['series_acc100']
        if k in b:
            for row in b[k]:
                ref=h[row['mode']]
                assert ref['rank']==row['rank'] and ref['seed']==row['seed'] and int(row['n'])==128
                check.append(dict(id=id,mode=row['mode'],hip=hip,P=P,block_mas=bg,
                    abs_delta=abs(float(ref['acc100'])-float(row['acc100'])),orbit_error=ref['angular_err']))
        output.append(r)
    assert max(floats(check,'orbit_error'))<2.e-9
    assert max(floats(check,'abs_delta'))<.09
    output.sort(key=lambda r:(list(names).index(r['id']),-r['hip'],r['block_mas'],r['period']))
    summary('summary_power',output)
    summary('summary_power_check',check)
    # Use Hipparcos only if available for that field.
    tab=[r for r in output if r['block_mas']==.03 and r['hip']==int(int(names[r['id']]['HipA'])>0)]
    assert len(tab)==340
    agg=[]
    for (p,),g in group(tab,'period').items():
        q=dict(P=p,targets=len(g))
        assert len(g)==20
        join(q,g,'raw_acc100 single_acc100 early_acc100 series_acc100 raw_amp95 accuracy_gain gain_over_series single_retained series_retained pitch_retained harmonic_retained')
        agg.append(q)
    summary('summary_power_by_period',agg)
if __name__=='__main__':combine()
