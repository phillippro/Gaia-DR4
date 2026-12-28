"""Replace the provisional multi-survey RV evidence entirely with published CLS detections and recovery flags."""
from legacy import *
from collections import Counter

def prepare_angles(data,condition):
    # Only same source and unambiguous period matches are used. No product with overlapping RV posteriors.
    st=read(D/'rv_stars.csv')
    d=by(read(D/'legacy_links.csv'),'idx')
    raw=load(R/'mass_samples.npz')
    masses=read(R/'masses.csv')
    cross=groups([dict(id=st[int(v['star'])]['dr4'],**v) for v in masses],'id')
    keys=[];g=rng('cls-orient')
    obs=data.event
    ci=np.zeros(len(obs.q))
    for i,row in enumerate(data.flags['events']):
        star=d[row['idx']]
        use=(data.owner==i)
        p=float(row['per_med'])
        possible=[v for v in cross[star['dr4']] if abs(np.median(raw['adopted'][int(v['key']),0])/p-1.)<.05]
        choose=len(possible)==1 and possible[0]['method']=='inclination_fit'
        n=sum(use)
        # Stellar-mass scales differ between studies. Use CLS projected quantities throughout.
        if condition and choose:
            samples=raw['adopted'][int(possible[0]['key'])]
            ci[use]=samples[6,g.permutation(samples.shape[1])[:n]]
        else:
            ci[use]=(np.arange(n)+g.random(n))/n
            ci[use]=g.permutation(ci[use])
        keys.append(dict(idx=row['idx'],name=star['name'],dr4=star['dr4'],period=p,projected_mj=row['mass_med'],
              planet=possible[0]['planet'] if len(possible)==1 else '',has_angle=int(choose),used_angle=int(condition and choose)))
    return ci,keys

def trial(response='hit',angle=False,status='all',steps=6,primary=False):
    # A separate experiment with published outcomes and a fixed identity-quality requirement.
    stars=read(D/'california.csv')
    keep=np.array([r['match']=='pass' and (not primary or r['main_cls']=='1') for r in stars])
    data=cdata(screen=response,status=status,primary=primary,draws=384)
    v=data.event;hits=keep[v.host]
    sel=data.selection
    trial=sel.slice(keep[sel.host])
    owners=np.unique(data.owner[hits]);data.flags['events']=[data.flags['events'][j] for j in owners]
    data.keys=[data.keys[j] for j in owners]
    data.owner=np.searchsorted(owners,data.owner[hits])
    data.event=obs=v.slice(hits)
    a,labels=prepare_angles(data,angle)
    obs.q=obs.q/np.sqrt(1.-a*a)
    obs.w*=(obs.q<40.)
    assert (np.bincount(data.owner,weights=obs.w)>0).all()
    g=rng('cls-trial',steps)
    u=((np.arange(steps)+g.random((len(trial),steps)))/steps).ravel()
    out=Cloud(*(np.repeat(v,steps) for v in vars(trial).values()))
    out.q=out.q/np.sqrt(1-u*u)
    out.w/=steps
    data.selection=out.slice(out.q<40.).check()
    data.nstars=int(keep.sum())
    fold=np.arange(len(stars))%2
    rng('legacy',2).shuffle(fold)
    data.flags['sizes']=np.bincount(fold[keep])
    assert sum(data.flags['sizes'])==data.nstars
    return data,labels

def run():
    ga=Likelihood(gdata(legacy=True,draws=256))
    assert ga.data.nstars==338514 and len(ga.data.keys)==443
    assert not (set(ga.data.keys)&{r['dr4'] for r in read(D/'legacy_links.csv')})
    print(ga.data.info(),flush=True)
    rows=[]
    for tag,attrs in [('isotropic',{}),('period_match',dict(angle=True)),('known',dict(status='K')),
                      ('precise',dict(response='5')),('primary',dict(primary=True)),('double_nodes',dict(steps=12))]:
        sample,links=trial(**attrs)
        if tag=='period_match':save(R/'cls_matches.csv',links)
        cls=Likelihood(sample)
        for feat,band in [('fixed','planet'),('small_grains','planet'),('grown_grains','planet'),('early','planet'),('fixed','heavy'),('fixed','jupiter')]:
            group=Joint(ga,cls).template(feat,band)
            single=Joint(cls)
            uses=[single] if band=='jupiter' else [single,group]
            for model in uses:
                peak=model.best()
                rows.append(dict(case=tag,sample=model.label,feature=feat,band=band,A=peak,delta=model.delta(peak),
                             doubling=model.delta(1.),slope=model.slope(0.),stars=sample.nstars,events=cls.n,hosts=len(np.unique(sample.event.host)),
                             gaia_stars=ga.data.nstars if len(model.terms)==2 else 0,gaia_events=ga.n if len(model.terms)==2 else 0,
                             matches=sum(q['used_angle'] for q in links),nodes=len(sample.selection)))
            if band=='planet':print(tag,feat,sample.nstars,cls.n,round(peak,2),round(rows[-1]['doubling'],3),flush=True)
        save(R/'replacement.csv',rows)
if __name__=='__main__':run()
