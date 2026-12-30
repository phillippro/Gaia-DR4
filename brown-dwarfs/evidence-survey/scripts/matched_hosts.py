"""Host contrasts under identical period and reflex length measures.

Normalize at fixed mass ratio, keep independent phase and orientation
draws on each host in AB, and compare matched cross-host bridges against
the path through the null. The nominal A and B mass scales can differ.
"""
from paired_view import *
def readone(rows,keys):
    x=group(rows,keys)
    assert all(len(v)==1 for v in x.values())
    return {k:v[0] for k,v in x.items()}
def cross(out,g,a_favor):
    u=floats(g,'ln_BA')
    over=min(floats(g,'overlap'))
    half=max(floats(g,'half'),default=np.inf)
    err=max(max(floats(g,'clone_error_'+k)) for k in 'AB')
    span=max(u)-min(u) if u else np.inf
    stable=(len(u)==len(g) and over>.12 and half<.35 and span<.32)
    x=median(u) if u else np.nan
    chosen=x if stable else a_favor
    out.update(BA=exp(chosen) if abs(chosen)<690 else '',ln_BA=chosen,method_BA='transfer' if stable else 'via_null',
       ln_transfer=x,min_overlap_BA=over,max_half_BA=half,spread_BA=span,ln_path_BA=a_favor,
       ln_closure=x-a_favor,clone_err=err,flag_BA=int((not stable and (out['flag_A0'] or out['flag_B0'])) or
       len(g)<2 or (stable and abs(x-a_favor)>.5)))
    for k in 'AB':
        for f in ['common','rv','sky']:
            v=floats(g,f+'_'+k)
            if v:out[f+'_'+k]=median(v)
def main():
    prior=stack('paired/equal/prior_*.csv')
    ix=readone(prior,'case rep j')
    paths=readone(read('results/paired_paths.csv'),'case rep')
    base=readone(read('results/paired_edges.csv'),'case test')
    diffs=stack('paired/equal/cross_*.csv')
    edges=[];allrows=[];repeats=[]
    for (c,),g in sorted(group(diffs,'case').items()):
        assert len(g)>=2
        row=dict(key=c.split('-')[0],case=c,r=len(g))
        rr={t['rep']:dict(case=c,rep=t['rep'],cross=t['ln_BA'],overlap=t['overlap']) for t in g}
        assert len(rr)==len(g)
        for (l,h),k in ED.items():
            ref=base[c,k];mode=ref['method']
            assert len(g)==int(ref['reps'])
            zz=[];vals=[];counts=[]
            for j in [l,h]:
                s=[ix[c,r,j] for r in rr]
                zz.append(lnmean(floats(s,'logz_new')))
                counts+=floats(s,'ess')
            for r in rr:
                x=ix[c,r,l];y=ix[c,r,h]
                ns=float(y['logz_new'])-float(x['logz_new'])
                delta=log(float(y['ratio'])/float(x['ratio']))
                src=paths[c,r]
                assert abs(ns-delta-float(src['ns_'+k]))<1.e-6
                bridge=num(src['bridge_'+k])+delta
                r0=dict(ns=ns,bridge=bridge,correction=delta)
                for t,val in r0.items():rr[r][k+'_'+t]=val
                vals.append(bridge if mode=='bridge' else ns)
            z=median(vals) if mode=='bridge' else zz[1]-zz[0]
            span=max(vals)-min(vals)
            flag=int(int(ref['caution']) or min(counts)<200 or span>(.32 if mode=='bridge' else 1.3))
            row['ln_'+k]=z;row[k]=exp(z) if abs(z)<690 else '';row['flag_'+k]=flag
            edges.append(dict(case=c,test=k,method=mode,min_ess=min(counts),old_BF=ref['BF'],ln_new=z,BF=row[k],flag=flag,
                   ln_min=min(vals),ln_max=max(vals),ln_span=span,nested=zz[1]-zz[0],n=len(g)))
        for r,val in rr.items():
            src=ix[c,r,'3'];assert float(src['maxw'])<.10
            val['path']=val['B0_ns']-val['A0_ns'];repeats.append(val)
        cross(row,g,row['ln_B0']-row['ln_A0'])
        row['cycle']=row['ln_B0']+row['ln_AB_B']-row['ln_A0']-row['ln_AB_A']
        row['conditional_AB_A']=row['AB_A']
        row['mB95_typical']=median(float(ix[c,r,'3']['mB95']) for r in rr)
        allrows.append(row)
    summary('matched_hosts',allrows)
    summary('matched_edges',edges)
    summary('matched_paths',repeats)
    summary('matched_transfers',diffs)
    summary('matched_priors',prior)
def known(tied=False):
    folder='paired/tied/' if tied else 'paired/coexisting/'
    prefix='direct_pairs' if tied else 'coexisting'
    g=group(stack(folder+'bridge_*.csv'),'case')
    if not g:return
    crossg=group(stack(folder+'cross_*.csv'),'case')
    fits=group(stack(folder+'fit_*.csv'),'case')
    keep=[k for k in g if len(g[k])==4*len(crossg[k])==len(fits[k]) and len(crossg[k])>=2]
    if not keep:return
    B=analyze([r for k in keep for r in g[k]],[r for k in keep for r in fits[k]],prefix)
    tab=[]
    for q in B:
        c=q['case']
        row=dict(case=c,n=q['reps'])
        for k in ED.values():
            row[k]=q['BF_'+k];row['flag_'+k]=q['flag_'+k]
        cross(row,crossg[(c,)],q['ln_B0']-q['ln_A0'])
        values=next(r for r in read('results/'+prefix+'_params.csv') if r['case']==c and r['model']=='AB')
        for k in 'Plo Phi Pb50 Pc50 mc50 radial_overlap mA50 mB95 aB95'.split():row[k]=values.get(k,'')
        if tied:
            for prop in ['n_A','n_B','nrv','images','nhip','nrvs','nground']:row[prop]=q.get(prop,'')
            first=next((v for v in read('results/matched_hosts.csv') if v['case']==c),None)
            if first:
                for k in ['B0','BA','A0','AB_A','AB_B']:
                    row[k+'_initial']=first[k]
                    row[k+'_logdiff']=log(float(row[k]))-float(first['ln_'+k])
        tab.append(row)
    summary('matched_resample' if tied else 'matched_hd89744',tab)
if __name__=='__main__':
    main();known();known(True)

