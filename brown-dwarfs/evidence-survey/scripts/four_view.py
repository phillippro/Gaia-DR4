"""Integrate paired changes on the same replicate before comparisons.

Every model already includes the long stellar orbit. T is a velocity
and angular term at the transit clock, A an independent short-period
planet and B a satellite. 'match' is a prior on reflex size, not the
planet frequency distribution or a second kind of velocity observation.
"""
from bright_view import *
def reduce4():
    d=stack(prefix+'fourFinal/score*csv')
    peaks=stack(prefix+'fourFinal/top*csv')
    out=[];changes=[];report=[];modes=[]
    assert len({r['seed']for r in d})==66
    for ix,u in labels(d,'case band kind'):
        g=group(u,'term')
        large=ix['band']=='large'
        required={'Transit','T_prior','match_prior','match','matched_T'}
        if not large:required.update('A_prior A A_rv AB B BT AT ABT'.split())
        assert {k for k, in g}==required
        base={z['seed']for z in u}
        assert len(base)==(10 if ix['case']=='check' and ix['kind']=='main'else 4)
        evidence={'zero':0.};bank={'zero':{s:0. for s in base}}
        flags={'zero':0}
        for (m,),v in sorted(g.items()):
            assert len(v)==len(base) and {r['seed']for r in v}==base
            L=avg(v,'logz')
            s=dict(**ix,term=m,**qa(v),logz=L,scatter=rms(v,'logz'),full_span=spread(v,'logz'),
                   max_half=max(floats(v,'half')),max_unresolved=max(floats(v,'first_error')),reintegrated=int(sum(floats(v,'n_grid'))))
            assert max(s['velocity'],s['qr'],s['rule'])<.0001
            if m.endswith('_prior'):assert abs(L)<.05
            quant(s,v,'K m e period moon earth transit_K')
            stats(s,v,'gt1')
            for k in [a for a in v[0]if a.startswith('near_')]:
                val=floats(v,k)
                if not val:continue
                assert len(val)==len(v)
                weight=[exp(float(q['logz'])-L)for q in v]
                s[k]=mean([x*y for x,y in zip(weight,val)])
            s['caution']=int(s['peak']>.10 or s['least_ess']<100 or s['scatter']>.10)
            out.append(s);evidence[m]=L
            bank[m]={r['seed']:float(r['logz'])for r in v}
            flags[m]=s['caution']
        pairs=[('T','Transit','zero'),('matched','match','zero'),('matched_T','matched_T','Transit')]
        if not large:
            pairs.extend([('A','A','zero'),('B','B','zero'),('AB_A','AB','A'),('AB_B','AB','B'),
                   ('ABT','ABT','zero'),('AT_T','AT','Transit'),('AT_A','AT','A'),('BT_T','BT','Transit'),
                   ('ABT_AT','ABT','AT'),('ABT_BT','ABT','BT'),('ABT_AB','ABT','AB'),('A_sky','A','A_rv'),
                   ('B_match','B','match'),('BT_matchT','BT','matched_T')])
        z=dict(**ix,replicates=len(base))
        for label,x,y in pairs:
            r=[bank[x][k]-bank[y][k]for k in sorted(base)]
            z[label]=evidence[x]-evidence[y]
            ch=dict(**ix,relation=label,numerator=x,denominator=y,ln=z[label],factor=exp(z[label]),smallest=min(r),
                    largest=max(r),sd=stdev(r),warning_either=max(flags[x],flags[y]),
                    unstable_change=int(stdev(r)>.10 or max(r)-min(r)>.35))
            changes.append(ch)
        if not large:
            for h,j in [('A','A_prior'),('match','match_prior')]:z[j]=evidence[j]
            z['ln_B_after_T_mixed_A']=lse([evidence['BT'],evidence['ABT']])-lse([evidence['Transit'],evidence['AT']])
            z['ln_B_mixed_A_T']=lse([evidence[t]for t in ('B','BT','AB','ABT')])-lse([evidence[t]for t in ('zero','Transit','A','AT')])
            for m in ('A','AT','ABT'):
                u0=next(r for r in reversed(out)if r['term']==m)
                z[m+'_near_4158']=u0['near_41.58']
                z[m+'_near_9093']=u0['near_90.93']
                z[m+'_caution']=u0['caution']
        report.append(z)
    assert len(report)==12
    for ix,g in labels(peaks,'case band kind term'):
        assert len(g)==12*len({r['seed']for r in g})
        r=dict(**ix,n=len(g),fraction_41=sum(41.4<=float(t['p'])<=41.8 for t in g)/len(g))
        # Report the largest individual weights solely as convergence
        # diagnostics. Quantiles use all samples in the score files.
        p=max(g,key=lambda q:float(q['prob']))
        r.update({k:p[k]for k in 'p K e phase prob m kt seed index'.split()})
        modes.append(r)
    summary('hip54597_four_orbits',out)
    summary('hip54597_four_contrasts',changes)
    summary('hip54597_four',report)
    summary('hip54597_high_weight',modes)
if __name__=='__main__':reduce4()
