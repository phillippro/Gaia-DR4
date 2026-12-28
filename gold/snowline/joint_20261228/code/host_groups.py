"""Post hoc stellar-mass checks using independent normalizations for each host band."""
from likelihood import *
from forecast import bins
from collections import Counter
NAMES=('low','mid','high')
def subset(d,g):
    if d.name=='Gaia':
        key=lambda x:x.group//4
        cells=read(D/'field_strata.csv')
        sizes=np.array([sum(int(r['stars']) for r in cells if int(r['stratum'])//4==g and int(r['stratum'])%2==k) for k in [0,1]])
        z=d.flags['tw']['stratum']
        take=z//4==g
        const=np.bincount(z[take]%2,d.flags['tw_weight'][take],minlength=2)
    else:
        stars=rbase()[0]
        hgroup=np.searchsorted([.80,1.],arr(stars,'msun'),side='right')
        key=lambda x:hgroup[x.host]
        allstars=d.flags['targets']&(hgroup==g)
        # The actual folds are fixed by the full parent, including stars whose trials all missed.
        v=np.array([r['primary'] for r in stars]);fold=np.zeros(len(stars),int)
        for j,inst in enumerate(['AAT','CLS','HARPS']):
            ii=np.flatnonzero(v==inst)
            fold[rng('holdout',j).permutation(ii)]=np.arange(len(ii))%2
        sizes=np.bincount(fold[allstars],minlength=2)
        const=np.zeros(2)
    keep=key(d.event)==g
    sel=key(d.selection)==g
    ev=np.unique(d.owner[keep])
    return Data(d.name,d.event.slice(keep),d.selection.slice(sel),[d.keys[i] for i in ev],np.searchsorted(ev,d.owner[keep]),
            d.bg[ev],const,dict(sizes=sizes,msk=sel,original=ev),sum(sizes))

def profile_one(t,feat,label,tag,cv=True):
    j=Joint(t).template(feat)
    stats=j.report()
    diag=t.calc(t.fit().b,0.,True)
    info=dict(test=tag,stellar_group=label,**stats,stars=t.data.nstars,hosts=len(set(t.data.event.host)),
              expected_twin=sum(t.data.const),implied_twin=sum(diag['bg']))
    if cv:
        for h in (0,1):
            train=t.sub(1-h);target=t.sub(h)
            a=Joint(train).best()
            hold=lambda A:target.calc(train.fit(A).b,A)[-1]
            info['A_train_%d'%(1-h)]=a
            info['gain_on_%d'%h]=hold(a)-hold(0.)
            info['doubling_on_%d'%h]=hold(1.)-hold(0.)
        info['held_out']=info['gain_on_0']+info['gain_on_1']
    return info

def counts(t,d,g):
    dd=t.data
    ids=dd.flags['original'];mask=dd.flags['msk']
    f=t.calc(t.fit().b,0.,True)
    if d.name=='Gaia':
        obs=read(D/'field_events.csv')
        m=arr(obs,'host_msun')[ids]
        q=arr(obs,'mass_mj')[ids]
        p=arr(obs,'days')[ids]
        trial=d.flags['trial']
        s=bins(trial['m'][mask],trial['fitq'][mask],trial['fitp'][mask])['x']
        u=d.flags['tw'];keep=u['stratum']//4==g
        twin=bins(u['m'][keep],u['fitq'][keep],u['fitp'][keep])['x']
        wt=d.flags['tw_weight'][keep]
    else:
        stars,ma,z,v,lim=rbase()
        lookup=by(ma,'planet')
        draw=z['adopted'][[int(lookup[k]['key']) for k in dd.keys]]
        m=arr(stars,'msun')[[int(lookup[k]['star']) for k in dd.keys]]
        q=np.median(draw[:,5],axis=1);p=np.median(draw[:,0],axis=1)
        k=np.flatnonzero(d.flags['selected'])[mask]
        s=bins(arr(stars,'msun')[v['star'][k]],v['minimum'][k],v['p'][k])['x']
        twin=np.array([]);wt=np.array([])
    x=bins(m,q,p)['x']
    for label,delta in zip(('inner','central','outer'),(-.15,0.,.15)):
        yield dict(survey=d.name,stellar_group=NAMES[g],band=label,observed=sum(abs(x-delta)<.075),
             expected=sum(f['selection'][abs(s-delta)<.075])+sum(wt[abs(twin-delta)<.075]),stars=dd.nstars,n=len(dd.keys))

def run():
    tasks=[('baseline',{}),('no_twins',dict(twin=0.)),('high_twins',dict(twin=.005)),('intact',dict(noise='intact')),
       ('white',dict(noise='synthetic')),('stellar_5pct',dict(perturb=.05)),('uniform_e',dict(ecc_power=0.)),
       ('flex',dict(smooth='flex')),('smooth_only',dict(smooth='broad')),('wide',dict(smooth='wide')),
       ('control_A',dict(which=0)),('control_B',dict(which=1))]
    tasks+=[('drop_block_'+str(k),dict(jack=k)) for k in range(3)]
    rows=[];binned=[]
    for label,args in tasks:
        smooth=args.pop('smooth','period')
        d=gdata(draws=192 if label=='baseline' else 96,**args)
        for j in range(3):
            if label!='baseline' and j>0:continue
            one=subset(d,j)
            model=Likelihood(one,smooth)
            feats=['fixed','small_grains','early'] if label=='baseline' else ['fixed']
            for feat in feats:
                result=profile_one(model,feat,NAMES[j],label,cv=True)
                rows.append(result)
                print(label,NAMES[j],feat,'A',round(result['A'],3),'score',round(result['delta'],3),
                     'held',round(result['held_out'],3),flush=True)
            if label=='baseline':binned.extend(counts(model,d,j))
        save(R/'host_groups.csv',rows)
    d=rdata(draws=192,blocks=1)
    for j in range(3):
        m=Likelihood(subset(d,j))
        for feat in ['fixed','small_grains','early']:
            rows.append(profile_one(m,feat,NAMES[j],'baseline',cv=j!=0))
        binned.extend(counts(m,d,j))
    save(R/'host_groups.csv',rows);save(R/'host_bins.csv',binned)
if __name__=='__main__':run()
