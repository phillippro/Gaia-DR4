"""Fresh Gl 229 velocity experiments. Each path targets every proposed
comparison. Keep the two proposal labels and four different wide seeds
separate to assess sensitivity. Models are summed on the evidence scale.
"""
from robust_summary import *
from itertools import product
labels=['null','gap','triple']
diagnostic=['shared0','shared300','half300']
def average(G,col='ln'):
    return lse([float(v['baseZ'])+float(v[col]) for v in G])-log(len(G))
def compute(data,keys):
    out=[];records={};audit=[]
    dates=read('gl229/clock_rv.csv')
    num=len(set(u['rep'] for u in data))
    assert num==4
    spec=list(product(keys,'01','0123'))
    bycase=group(data,'noise kind group')
    assert len(bycase)==308
    for kind,obs in group(data,'key m rep kind group').items():
        if kind[3]=='contrast':
            assert len(obs)==14 and max(floats(obs,'ln'))-min(floats(obs,'ln'))<1.e-8
    for (noise,kind,g),rows in sorted(bycase.items()):
        assert sorted((v['key'],v['m'],v['rep']) for v in rows)==sorted(spec)
        for mode in ('0','1','mix'):
            scene=(mode,noise,kind,g)
            a=dict(noise=noise,kind=kind,group=g,A=mode)
            if g.isnumeric():a['barycentric_MJD']=' '.join(dates[int(c)]['bary'] for c in g)
            for name in keys:
                G=[v for v in rows if v['key']==name and (mode=='mix' or v['m']==mode)]
                assert len(G)==num*(1+(mode=='mix'))
                z=average(G)
                p=[exp(float(v['ln'])+float(v['baseZ'])-z-log(len(G))) for v in G]
                assert abs(sum(p)-1.)<1.e-7
                ea,eb=average(G,'end0'),average(G,'end300')
                np=exp(eb-z)/2
                assert abs(np-sum(w*float(v['origin300']) for w,v in zip(p,G)))<3.e-8
                assert abs(np+exp(ea-z)/2-1.)<1.e-8
                ess=1./sum(u*u/float(v['ess_outer']) for u,v in zip(p,G))
                peak=max(u*float(v['top']) for u,v in zip(p,G))
                rp=[average([v for v in G if v['rep']==str(k)]) for k in range(4)]
                leave=[average([v for v in G if v['rep']!=str(k)]) for k in range(4)]
                a.update({name+'_'+k:v for k,v in dict(ln=z,ess=ess,peak=peak,maxseed=max(p),minESS=min(floats(G,'ess_outer')),
                                     end0=ea,end300=eb,frac300=np,seed_spread=max(rp)-min(rp)).items()})
                a[name+'_weight_A']=sum(w for w,v in zip(p,G) if v['m']=='1')
                records[scene,name]=dict(rep=rp,jack=leave,end=[ea,eb])
                if mode=='mix' and noise in diagnostic and (kind in ['contrast','all'] or (kind=='common' and len(g)==2)):
                    audit.append(dict(key=name,noise=noise,kind=kind,group=g,ln=z,ess=ess,peak=peak,maxseed=max(p),
                        end0=ea,end300=eb,fraction300=np,spread=max(rp)-min(rp),max_change=max(abs(y-z) for y in leave)))
            ratios=[('gap','null','gap')]
            if 'triple' in keys:ratios += [('triple','null','triple'),('triple','gap','motion')]
            for x,y,q in ratios:
                d=a[x+'_ln']-a[y+'_ln'];a['ln_'+q]=d;a['BF_'+q]=exp(d)
                a[q+'_minESS']=min(a[t+'_ess'] for t in [x,y]);a[q+'_largest']=max(a[t+'_peak'] for t in [x,y])
                warn=a[q+'_minESS']<100 or a[q+'_largest']>.04 or max(a[t+'_maxseed'] for t in [x,y])>.55
                for dim in ['rep','jack','end']:
                    v=[r-s for r,s in zip(records[scene,x][dim],records[scene,y][dim])]
                    records[scene,q,dim]=v
                    a[q+'_'+dim+'_min']=exp(min(v));a[q+'_'+dim+'_max']=exp(max(v))
                    a[q+'_'+dim+'_width']=max(v)-min(v)
                    warn|=max(v)-min(v)>{'rep':.60,'jack':.32,'end':.35}[dim]
                a[q+'_flag']=int(warn)
            out.append(a)
    lookup={(v['A'],v['noise'],v['kind'],v['group']):v for v in out}
    for scene,a in lookup.items():
        base=scene[:2]+('all','all')
        for _,_,q in ratios:
            b=lookup[base];a['conditional_'+q]=exp(b['ln_'+q]-a['ln_'+q])
            tests=[u-v for u,v in zip(records[base,q,'rep'],records[scene,q,'rep'])]
            a['conditional_'+q+'_lo']=exp(min(tests));a['conditional_'+q+'_hi']=exp(max(tests))
            a['conditional_'+q+'_flag']=int(b[q+'_flag'] or a[q+'_flag'] or max(tests)-min(tests)>.45)
    return out,audit
def main():
    pre='--partial' in sys.argv
    it=int(next((v for v in sys.argv[1:] if v.isdigit()),9))
    tag='' if it==9 else '_'+str(it)
    data=stack('gl229/direct/refit_*_'+str(it)+'.csv')
    if it==10:
        # Only the m=1 normalizer and conditional population changed.
        # Match by the same independent outer reference, never by rank.
        assert {x['m'] for x in data}=={'1'}
        data.extend(stack('gl229/direct/refit_*_0_*_9.csv'))
        roots={x['rep']:x for x in stack('tables/gl_pool_merger_*.csv')}
        assert len(roots)==4
        for x in data:
            row=roots[x['rep']]
            ref='prior' if x['m']=='0' else 'baseZ'
            assert abs(float(x['baseZ'])-float(row[ref]))<1.e-8
    keys=labels[:2] if pre else labels
    data=[r for r in data if r['key'] in keys]
    assert len(data)==len(keys)*308*8
    assert max(abs(lse([float(r[k]) for k in ('end0','end300')])-log(2)-float(r['ln'])) for r in data)<1.e-7
    out,audit=compute(data,keys)
    if pre:
        summary('gl_refit_control'+tag,audit);return
    if it==10:
        # Compare with the preceding *identical* likelihood using the
        # older independent estimates for the stellar-source branch.
        refset={(x['A'],x['kind'],x['group'],x['noise']):x for x in read('results/gl_refit_all.csv')}
        for a in out:
            y=refset[a['A'],a['kind'],a['group'],a['noise']]
            for k in ['gap','triple','motion']:
                a['prev_'+k]=float(y['BF_'+k])
                a['update_'+k]=a['ln_'+k]-float(y['ln_'+k])
                if a['A']=='0':assert abs(a['update_'+k])<1.e-9
    live={(x['A'],x['kind'],x['group'],x['noise']):x for x in read('results/gl_velocity_components.csv')}
    for a in out:
        b=live[a['A'],a['kind'],a['group'],a['noise']]
        for k in ['gap','triple','motion']:
            a['change_'+k]=a['ln_'+k]-float(b['ln_'+k])
        a['old_caution']=b['caution'];a['old_motion']=b['BF_motion'];a['old_peak']=b['triple_peak']
    main=[a for a in out if a['kind']=='all']
    sel=[a for a in out if a['noise'] in diagnostic and a['A']=='mix' and a['kind'] in ['all','contrast','common']]
    summary('gl_refit_checks'+tag,audit);summary('gl_refit_all'+tag,out)
    summary('gl_refit_full'+tag,main);summary('gl_refit_common'+tag,sel)
    for a in sel:
        if a['kind']=='common' and len(a['group'])==1:continue
        print(a['noise'],a['kind'],a['group'],*(round(a[k],4) for k in ['BF_motion','motion_rep_min','motion_rep_max','motion_end_width','motion_minESS','motion_largest','motion_flag']))
if __name__=='__main__':main()
