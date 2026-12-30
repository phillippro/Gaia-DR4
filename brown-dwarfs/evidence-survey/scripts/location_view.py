"""Matched location of the wobble with full interferometric fields.

The direct null-to-host bridges and the two directions of sequential
integration are independent diagnostics of the numerical calculation.
Never multiply them as data. Marginal changes along a single path are
order dependent. Only report exact Shapley contributions for complete
sets of masks, and do not present unstable decompositions as measurements.
"""
from robust_summary import *
from itertools import permutations
import numpy as np
names='key hd case window'
def ref(k):return dict(zip(names.split(),k))
def top(r):return 15 if str(r['hd'])=='206893' else 7
def osc(v):return max(v)-min(v)
def oneline(base,k,values):
    if values:
        base[k]=median(values);base[k+'_low']=min(values);base[k+'_high']=max(values)
def direct():
    checks=stack('tables/loccheck_*csv')
    a=stack('tables/locfit_*csv')
    assert len({q['seed'] for q in a})==len(a)
    for t in checks+a:
        assert float(t['same_track'])<1.e-9 and float(t['absolute'])>1.e-10
        assert max(float(t[k]) for k in ('same_mask','check'))<1.e-5
        assert float(t['worst_moment'])<1.e-10
    summary('location_checks',checks)
    out=[];masks=[];effects=[]
    for key0,g in sorted(group(a,names).items()):
        tags=ref(key0);last=top(tags)
        series=group(g,'mask')
        raw={int(k[0]):x for k,x in series.items()}
        rows={}
        for mask,v in sorted(raw.items()):
            assert len({r['rep'] for r in v})==len(v)
            y=dict(**tags,mask=mask,label='B' if not mask else 'A' if mask==last else 'control',count=len(v))
            for k in ['bridge','overlap','split','ess_f','ess_r','forward','reverse','nested','allowed_A','allowed_B',
                      'allowed_both','P50','P05','P95','mB50','mA50','mA_above13','f50','incl50','length50','ess','check']:
                oneline(y,k,floats(v,k))
            y.update(range_log=osc(floats(v,'bridge')),ratio=exp(y['bridge']))
            y['caution']=int(y['count']<2 or y['overlap_low']<.04 or min(y['ess_f_low'],y['ess_r_low'])<300 or
                             y['split_high']>.17 or y['range_log']>.35)
            masks.append(y);rows[mask]=y
        if not {0,last}<=set(rows):continue
        base=rows[0];alt=rows[last]
        paired={int(t['rep']):float(t['bridge']) for t in raw[0]}
        rat=[paired[int(t['rep'])]-float(t['bridge']) for t in raw[last] if int(t['rep']) in paired]
        if not rat:continue
        r=dict(**tags,n=len(rat),lnB0=base['bridge'],lnA0=alt['bridge'],B0=base['ratio'],A0=alt['ratio'],
               B0_low=exp(base['bridge_low']),B0_high=exp(base['bridge_high']),
               A0_low=exp(alt['bridge_low']),A0_high=exp(alt['bridge_high']),logBA=median(rat),BA=exp(median(rat)),
               logBA_low=min(rat),logBA_high=max(rat),B_caution=base['caution'],A_caution=alt['caution'],
               pair_caution=int(base['caution'] or alt['caution'] or osc(rat)>.40),
               overlap_B=base['overlap_low'],overlap_A=alt['overlap_low'],
               geo_A_at_A=alt['allowed_A'],geo_A_at_B=base['allowed_A'],geo_B_at_B=base['allowed_B'],
               geo_B_at_A=alt['allowed_B'],alphaB=base['length50'],alphaA=alt['length50'],
               mB=base['mB50'],mA=alt['mA50'],fB=base['f50'],pB=base['P50'],pA=alt['P50'])
        if 'mA_above13' in alt:r['A_above13']=alt['mA_above13']
        out.append(r)
        # Include only measurements for which all the coalitions exist.
        for bits,mode in [([1,2,4]+([8] if last==15 else []),'separate'),([3,4]+([8] if last==15 else []),'joint')]:
            seqs=list(permutations(bits))
            wanted=set(int(mask) for seq in seqs for mask in np.cumsum([0]+list(seq)))
            if not wanted<=set(rows):continue
            joint=set.intersection(*[{int(v['rep']) for v in raw[mask]} for mask in wanted])
            for rep in sorted(joint):
                z={m:float(next(t['bridge'] for t in raw[m] if int(t['rep'])==rep)) for m in wanted}
                arr={v:[] for v in bits}
                for order in seqs:
                    old=0
                    for v in order:arr[v].append(z[old]-z[old|v]);old|=v
                mean={v:sum(u)/len(u) for v,u in arr.items()}
                assert abs(sum(mean.values())-(z[0]-z[last]))<1.e-10
                item=dict(**tags,rep=rep,grouping=mode,paths=len(seqs),ln_BA=z[0]-z[last],
                          unstable_masks=sum(rows[w]['caution'] for w in wanted))
                for v in bits:
                    k={1:'Gaia',2:'Hipparcos',3:'absolute',4:'RV',8:'image_c'}[v]
                    item[k]=mean[v];item[k+'_min']=min(arr[v]);item[k+'_max']=max(arr[v])
                effects.append(item)
    summary('location_null',out);summary('location_masks',masks);summary('location_attribution',effects)
    return out
def paths(direct):
    paths=[];chan=[];keyL=names.split()
    for path in sorted(D.glob('tables/locpath_result_*csv')):
        g=read(path);end=g[-1];last=top(end)
        reverse=int(end['reverse']);sgn=1 if reverse else -1
        assert [int(a['seq']) for a in g]==list(range(3+(last==15)))
        assert len({r['seed'] for r in g})==1
        tag=tuple(end[c] for c in keyL)
        r=dict(**ref(tag),reverse=reverse,rep=end['rep'],source=end['source'],seed=end['seed'],
               n=end['n'],moves=end['moves'],original=end['original'],raw_ess=end['raw_ess'],check=end['check'],
               order='-'.join(v['channel'] for v in g),parent_min=min(floats(g,'parents')),steps=sum(floats(g,'steps')))
        pos=last if reverse else 0;total=0.
        for v in g:
            ch=int(v['channel']);assert pos==int(v['initial'])
            pos^=ch;assert pos==int(v['end'])
            step=sgn*float(v['increment']);total+=step
            assert abs(total-float(v['ln_BA']))<1.e-6
            k={1:'Gaia',2:'Hipparcos',4:'RV',8:'image_c'}[ch]
            r[k]=step
            chan.append(dict(**ref(tag),reverse=reverse,rep=end['rep'],seed=end['seed'],instrument=k,increment=step,
                             mask=int(v['initial']) if not reverse else int(v['end']),parents=v['parents'],steps=v['steps']))
        assert pos==(0 if reverse else last) and float(end['check'])<1.e-5
        r.update(logBA=total,BA=exp(total),log_end_null=end['ln_end_null'],geo_A=end['geo_A'],geo_B=end['geo_B'],
                 end_p50=end['p50'],end_p95=end['p95'],polar=end['polar'])
        paths.append(r)
    assert len({p['seed'] for p in paths})==len(paths)
    summary('location_paths',paths);summary('location_steps',chan)
    groups=group(paths,names+' reverse')
    results=[]
    for diag in direct:
        k=tuple(diag[c] for c in keyL)
        out=dict(**diag)
        for t,label in [(0,'forward'),(1,'backward')]:
            rows=groups.get(k+(t,),[])
            if not rows:continue
            values=floats(rows,'logBA')
            oneline(out,label,values)
            out[label+'_n']=len(rows);out[label+'_parents']=min(floats(rows,'parent_min'))
            out[label+'_orders']=len({r['order'] for r in rows})
            out[label+'_spread']=osc(values);out[label+'_BA']=exp(out[label])
            out[label+'_gap']=out[label]-diag['logBA']
        if all(c in out for c in ['forward','backward']):
            out['direction_gap']=out['forward']-out['backward']
            out['repeatable']=int(all(out[c+'_orders']>=6 and out[c+'_spread']<.65 and
                  out[c+'_parents']>=50 for c in ('forward','backward')) and abs(out['direction_gap'])<.25)
            out['agreement']=int(out['repeatable'] and not diag['pair_caution'] and
                                max(abs(out[c+'_gap']) for c in ('forward','backward'))<.35)
        results.append(out)
    summary('location_comparison',results)
if __name__=='__main__':paths(direct())

