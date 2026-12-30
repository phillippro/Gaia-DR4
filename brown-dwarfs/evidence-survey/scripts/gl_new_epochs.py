"""Predictive odds from full refits before and after adding closure phases.

Differences in log odds use one instrument model, the same clock, inner
period branch, physical priors and all the same pre-observation data. They
avoid evaluating a rare likelihood on a sparsely sampled earlier posterior.
A separate held-out calculation is retained only as a convergence check.
"""
from robust_summary import *
def run():
    stages=['legacy_bary','dec_bary','all_bary']
    coords='sample kind mode iteration variant'
    a=group(read('results/gl_compared.csv'),coords)
    src={tuple(r[k] for k in coords.split()):r for r in read('results/gl_ratio.csv')}
    blind=group(read('results/gl_blind.csv'),'sample target kind mode it held_out')
    results=[]; mixed=[]; catalogue=[]
    for i,x in enumerate(stages):
        inp=[r for r in read('results/gl_inner.csv') if r['sample']==x]
        if not inp:continue
        for (kind,),g in group(inp,'variant').items():
            assert len({(r['files'],r['epochs'],r['channels']) for r in g})==1
            r=dict(sample=x,kind=kind,files=g[0]['files'],epochs=g[0]['epochs'],channels=g[0]['channels'],n=len(g))
            join(r,g,'P16 P50 P84 M16 M50 M84 f50 Kratio50 i50 e50 cpJ550 cpJ650 lnZ')
            r['miness']=min(floats(g,'ess'));catalogue.append(r)
        for j,y in enumerate(stages[i+1:],i+1):
            for (s,k,m,it,v),u in sorted(src.items()):
                if s!=x or v not in ('half300','half600','peri4','peri5','flat_mass','step300','shared0','corr0_s0'):continue
                label=(y,k,m,it,v)
                if label not in src:continue
                target=src[label];key=(x,k,m,it,v)
                g1={r['rep']:r for r in a[key]};g2={r['rep']:r for r in a[label]}
                if len(g1)<2 or set(g1)!=set(g2):continue
                delta=[float(g2[r]['lnBF'])-float(g1[r]['lnBF']) for r in g1]
                assert all(abs(float(g2[r]['baseZ'])-float(g1[r]['baseZ']))<2.e-6 for r in g1)
                p=float(u['log_evidence_difference']);q=float(target['log_evidence_difference'])
                row=dict(old=x,new=y,kind=k,mode=m,it=it,variant=v,ln_before=p,ln_after=q,
                    prior_BF=exp(p),new_BF=exp(q),ln_prediction=q-p,predictive_factor=exp(q-p),
                    lo=min(delta),hi=max(delta),min_wide=min(floats([u,target],'min_wide')),
                    maxw=max(floats([u,target],'max_wide')),n=len(g1))
                row['caution']=int(u['caution']=='1' or target['caution']=='1' or max(delta)-min(delta)>.70)
                if v=='half300':
                    direct=blind.get((x[:-5],y[:-5],k,m,it,'joint' if j-i==2 else str(j+4)),[])
                    if direct:
                        row.update(frozen_ess=min(floats(direct,'ess_min')),frozen_largest=max(floats(direct,'max_weight')),
                                   frozen_flag=int(any(r['caution']=='1' for r in direct)))
                        join(row,direct,'ln_prediction',[min,max],['frozen_low','frozen_high'])
                results.append(row)
        # End of one training sample.
    for key,rows in group(results,'old new kind it variant').items():
        x,y,k,it,v=key;M={r['mode']:r for r in rows}
        for m,n in [('0','1'),('5','6'),('7','8')]:
            if not (m in M and n in M):continue
            def mix(t):
                r=[src[(t,k,b,it,v)] for b in (m,n)]
                return lse(floats(r,'ln1'))-lse(floats(r,'ln0'))
            p,q=mix(x),mix(y)
            assert min(M[m]['ln_after'],M[n]['ln_after'])-.0001<=q<=max(M[m]['ln_after'],M[n]['ln_after'])+.0001
            mixed.append(dict(old=x,new=y,kind=k,it=it,variant=v,baseline=m,old_BF=exp(p),new_BF=exp(q),
                ln_prediction=q-p,predictive_factor=exp(q-p),caution=max(M[m]['caution'],M[n]['caution'])))
    summary('gl_addition',results);summary('gl_added_mix',mixed);summary('gl_inner_dates',catalogue)
if __name__=='__main__':run()
