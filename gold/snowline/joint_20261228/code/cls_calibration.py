"""Compare the proxy with actual CLS detection labels. Keep all stars and trial elements paired.

For the likelihood contrast, change only exposure. Keep a common angular grid,
the original CLS measurement draws and the same Gaia parent for every mask.
"""
from cls_replay import domain,limits
from replacement import trial
from likelihood import *

def inputs():
    raw=load(D/'california_trials.npz')
    v=load(R/'cls_replay.npz')
    j=v['row']
    np.testing.assert_array_equal(j,np.flatnonzero(domain(raw)))
    z={k:val[j] for k,val in raw.items()}
    h=z['idx'].astype(int)
    cat=read(D/'california.csv')
    low=by(read(D/'low_mass_targets.csv'),'dr4')
    m=arr(cat,'m')
    bmass=np.array([number(low.get(r['dr4'],{}).get('rv_msun')) for r in cat])
    assert np.isfinite(bmass).sum()==52
    assert [r['name'] for r in cat if r['dr4'] in low and not int(r['main_cls'])]==['215152','24916']
    assert all(r['match']=='pass' for r in cat if r['dr4'] in low)
    tag=np.array([r['main_cls']=='1' for r in cat])
    good=np.array([r['match']=='pass' for r in cat])
    assert tag.sum()==346 and good.sum()==493
    p=z['p']
    hit=z['hit'].astype(bool)
    accurate=hit&(abs(z['recovered_p']/p-1.)<=.05)
    labels={'archive_flag':hit,'archive_05':accurate,'archive_20':hit&(abs(z['recovered_p']/p-1.)<=.20)}
    for a in ['independent','correlated','intact']:
        threshold=limits('primary',a!='independent')['rv']
        detection=v[a+'_rv_stat']>threshold
        labels[a+'_signal']=v[a+'_signal']>10
        for eps in ['05','20']:
            labels[a+'_'+eps]=detection&(abs(v[a+'_rv_p']/p-1.)<=int(eps)/100.)
    labels['control_05']=(v['control_rv_stat']>limits('primary',True)['rv'])&(abs(v['control_rv_p']/p-1.)<=.05)
    labels['intact_new_05']=labels['intact_05']&~labels['control_05']
    return z,h,cat,m,bmass,tag,good,labels

def summarize(z,h,cat,m,bmass,tag,good,labels):
    rows=[];lowrows=[]
    subsets=[('all',np.ones(len(m),bool)),('main_cls',tag),('secure',good),('low52',np.isfinite(bmass)),('low51',np.isfinite(bmass)&np.array([r['name']!='215152' for r in cat]))]
    for sample,stars in subsets:
        # Reproduce the earlier pilot on the Bonomo radius scale for both pilot variants.
        x=(np.log10(axis(z['p'],bmass[h],z['m'])/(2.7*bmass[h])) if sample.startswith('low')
          else np.log10(z['a']/(2.7*m[h])))
        for mass,lo,hi in [('all',.3,20.),('jupiter',.5,2.),('heavy',5.,20.)]:
            subset=stars[h]&(z['m']>=lo)&(z['m']<hi)
            for region,zone in [('full',True),('inside',(x>=-.225)&(x<-.075)),('central',(x>=-.075)&(x<.075)),
                    ('outside',(x>=.075)&(x<.225)),('1-2',z['a']<2.),('2-4',(z['a']>=2)&(z['a']<4)),('4-10',z['a']>=4)]:
                take=subset&zone
                ids,inv=np.unique(h[take],return_inverse=True)
                counts=np.bincount(inv)
                n=len(inv)
                if sample=='low52' and mass=='jupiter' and region in ('inside','central','outside'):
                    for i in np.flatnonzero(stars):
                        sub=take&(h==i)
                        lowrows.append(dict(idx=i,name=cat[i]['name'],dr4=cat[i]['dr4'],main_cls=int(tag[i]),region=region,
                           trials=int(sub.sum()),**{k:int(v[sub].sum()) for k,v in labels.items()}))
                for test,b in labels.items():
                    if test.startswith('archive') or test=='control_05':continue
                    baseline='archive_flag' if test.endswith('signal') else 'archive_'+test[-2:]
                    base=labels[baseline][take]
                    found=b[take]
                    paired=found.astype(float)-base
                    avg=paired.mean()
                    delta=np.bincount(inv,weights=paired)
                    sd=np.linalg.norm(delta-counts*avg)*np.sqrt(len(ids)/(len(ids)-1))/n
                    rows.append(dict(sample=sample,mass=mass,region=region,proxy=test,reference=baseline,targets=int(stars.sum()),
                         contributing=len(ids),trials=n,archive=int(base.sum()),proxy_hits=int(found.sum()),both=int((found&base).sum()),
                         archive_only=int((base&~found).sum()),proxy_only=int((found&~base).sum()),neither=int((~base&~found).sum()),
                         published=base.mean(),estimated=found.mean(),gap=avg,cluster_se=sd,host_mean_gap=np.mean(delta/counts)))
    save(R/'cls_replay_summary.csv',rows)
    save(R/'cls_replay_low.csv',lowrows)
    for r in rows:
        if ((r['sample'],r['mass'],r['region'])==('all','all','full') or
           (r['sample']=='low52' and r['mass']=='jupiter' and r['region'] in ('central','outside'))) and r['proxy'] in (
           'independent_signal','independent_05','correlated_05','intact_05'):
            print(r['sample'],r['region'],r['proxy'],r['trials'],r['archive'],r['proxy_hits'],
                *(round(r[k],4) for k in ['published','estimated','gap','cluster_se']),flush=True)
    return rows

def refit(z,h,cat,m,bmass,tag,good,labels):
    from dataclasses import replace
    d,_=trial()
    assert len(d.keys)==59 and d.nstars==493
    # Stratified cos(i) at identical points for all masks. Only the recovery indicator changes.
    nstep=6
    u=((np.arange(nstep)+rng('paired_orient').random((len(h),nstep)))/nstep).ravel()
    own=h.repeat(nstep)
    q=z['m'].repeat(nstep)/np.sqrt(1-u*u)
    w=(np.log(10.)*np.log(20./.3)/np.bincount(h)[own])/nstep
    folds=np.arange(len(cat))%2
    rng('legacy',2).shuffle(folds)
    sel=Cloud(q,z['a'].repeat(nstep),z['p'].repeat(nstep),z['e'].repeat(nstep),m[own],np.zeros(len(q)),w,
             own,folds[own],np.zeros(len(q),int)).check()
    used=good[own]&(q<40.)
    ga=Likelihood(gdata(legacy=True,draws=256))
    models=[('fixed','planet'),('small_grains','planet'),('grown_grains','planet'),('early','planet'),('fixed','jupiter')]
    gscore={(f,b):Joint(ga).template(f,b).delta(1.) if b!='jupiter' else 0. for f,b in models}
    rows=[]
    for label in ['archive_flag','archive_05','independent_signal','independent_05','correlated_signal','correlated_05','intact_05','intact_new_05']:
        mask=labels[label]
        support=used&mask.repeat(nstep)
        sample=replace(d,selection=sel.slice(support),flags={'sizes':d.flags['sizes']})
        model=Joint(Likelihood(sample))
        for f,b in models:
            j=model.template(f,b)
            c=j.delta(1.)
            rows.append(dict(response=label,feature=f,band=b,stars=d.nstars,events=len(d.keys),
                 selected=int((mask&good[h]).sum()),nodes=len(sample.selection),cls_doubling=c,gaia_doubling=gscore[f,b],
                 sample='Gaia+CLS' if b!='jupiter' else 'CLS',doubling=c+gscore[f,b]))
        print(label,round(rows[-5]['doubling'],4),round(rows[-4]['doubling'],4),flush=True)
    save(R/'cls_replay_influence.csv',rows)
if __name__=='__main__':
    inp=inputs()
    summarize(*inp)
    refit(*inp)
