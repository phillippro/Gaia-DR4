"""Matched orbit comparisons for resolved pairs. Apply the normalized
restricted prior to every model. The two independent host orbits in
AB retain separate normalized distributions on the common support.
"""
from matched_hosts import *
from statistics import mean
def compute(tags,prefix,inputs):
    prior=sum([stack('extended/exchange/model_'+tag+'_*.csv') for tag in tags],[])
    diffs=sum([stack('extended/exchange/path_'+tag+'_*.csv') for tag in tags],[])
    ix=readone(prior,'case rep cap model')
    paths=readone(sum([read('results/'+p+'_paths.csv') for p in inputs],[]),'case rep')
    base=readone(sum([read('results/'+p+'_edges.csv') for p in inputs],[]),'case test')
    assert len(prior)==4*len(diffs) and len(set(t['seed'] for t in diffs))==len(diffs)
    out=[];edges=[];runs=[]
    for (c,cap),g in sorted(group(diffs,'case cap').items()):
        rr=sorted([t['rep'] for t in g]);assert len(set(rr))==len(g)>=2
        d=dict(key=c.split('-')[0],case=c,cap=cap,reps=len(rr))
        estimates={r:dict(**d,rep=r) for r in rr}
        for ident,k in ED.items():
            a,b=ident
            ref=base[c,k];mode=ref['method']
            assert len(rr)==int(ref['reps'])
            values=[];counts=[];weights=[];zs=[]
            for j in [a,b]:
                runs0=[ix[c,r,cap,j] for r in rr]
                counts+=floats(runs0,'ess');weights+=floats(runs0,'peak')
                zs.append(lnmean(floats(runs0,'lnZ')))
            for r in rr:
                x,y=ix[c,r,cap,a],ix[c,r,cap,b]
                correction=log(float(y['ratio'])/float(x['ratio']))
                ns=float(y['lnZ'])-float(x['lnZ'])
                assert abs(ns-correction-float(paths[c,r]['ns_'+k]))<1.e-6
                u=num(paths[c,r]['bridge_'+k])+correction if mode=='bridge' else ns
                estimates[r].update({k+'_correction':correction,k+'_used':u,k+'_ns':ns})
                values.append(u)
            delta=median(values) if mode=='bridge' else zs[1]-zs[0]
            span=max(values)-min(values)
            bad=int(int(ref['caution']) or min(counts)<200 or max(weights)>.05 or span>(.32 if mode=='bridge' else 1.30))
            d['ln_'+k]=delta;d[k]=exp(delta) if abs(delta)<690 else '';d['flag_'+k]=bad
            edges.append(dict(case=c,cap=cap,test=k,n=len(g),method=mode,ess=min(counts),maxw=max(weights),logBF=delta,
                BF=d[k],flag=bad,base=ref['BF'],nested=zs[1]-zs[0],spread=span))
        runs.extend(estimates.values())
        cross(d,g,d['ln_B0']-d['ln_A0'])
        assert d['clone_err']<1.e-8
        d['cycle']=d['ln_B0']+d['ln_AB_B']-d['ln_A0']-d['ln_AB_A']
        d['mix']=exp(lse([d['ln_B0'],d['ln_A0']+d['ln_AB_A']])-lse([0.,d['ln_A0']]))
        d['flag_mix']=max(d['flag_B0'],d['flag_AB_A'],int(d['flag_A0'] and abs(d['ln_B0']-d['ln_AB_A'])>.30))
        d['min_eff']=min(float(ix[c,r,cap,str(k)]['ess']) for r in rr for k in range(4))
        for k in ['massB95','massA95','alphaA95','alphaB95','PB50']:
            d[k]=median(float(ix[c,r,cap,'3'][k]) for r in rr)
        if int(cap):
            assert d['massB95']<float(cap) and d['massA95']<float(cap)
        out.append(d)
    summary(prefix+'_support',prior);summary(prefix+'_direct',diffs)
    summary(prefix+'_estimates',runs);summary(prefix+'_edges',edges);summary(prefix+'_hosts',out)
    return out
def main():
    rows=compute(['prior','base','surf'],'exchange',['paired','extended'])
    assert len(rows)==72
    old=readone(read('results/matched_hosts.csv'),'case')
    agree=[]
    for t in rows:
        c=t['case']
        if (c,) not in old or t['cap']!='0':continue
        ref=old[c,]
        dif=max(abs(float(ref['ln_'+k])-t['ln_'+k]) for k in ED.values())
        assert dif<1.e-7,(c,dif)
        agree.append(dict(case=c,through_null=dif,transfer=abs(t['ln_transfer']-float(ref['ln_transfer'] or 'nan'))))
    summary('exchange_check',agree)
    assert len(agree)==14
    b=readone(rows,'case cap')
    primary=[v['case'] for v in read('results/extended_survey.csv') if v['usable']=='1']
    primary+=[v['key'] for v in read('paired/targets.csv')]
    merged=[]
    for c in primary:
        p=b[c,'0'];v=b[c,'13'];w=b.get((c+'-angle','0'),{})
        x=dict(key=p['key'],case=c)
        for z,label in [(p,''),(v,'ceiling_'),(w,'angle_')]:
            for k in ['B0','A0','BA','AB_A','mix','min_overlap_BA','method_BA','flag_BA','flag_mix','cycle','ln_closure','min_eff']:
                if k in z:x[label+k]=z[k]
        merged.append(x)
        if c in primary[:11]:print(c,*[round(z[k],3) for z in (p,v) for k in ['B0','A0','BA','mix','flag_BA']])
    summary('exchange_primary',merged)
if __name__=='__main__':main()
