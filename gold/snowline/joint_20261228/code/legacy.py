"""Independent, projected-mass CLS I replication. This likelihood is never summed with that of the primary survey."""
from likelihood import *

def cdata(screen='hit',status='all',projected='all',primary=False,draws=128):
    stars=read(D/'california.csv')
    trials=load(D/'california_trials.npz')
    membership=np.array([r['main_cls']=='1' or not primary for r in stars])
    rv=read(D/'california_events.csv')
    masses=arr(stars,'m')
    random=rng('legacy',2)
    fold=np.arange(len(stars))%2
    random.shuffle(fold)
    def good(m,a):
        v=(m>=.3)&(m<20)&(a>=1.)&(a<10.)
        if projected=='jupiter':v&=(m>=.5)&(m<2.)
        elif projected=='heavy':v&=m>=5.
        return v
    events=[u for u in rv if membership[int(u['idx'])] and good(float(u['mass_med']),float(u['axis_med'])) and (status=='all' or u['status']==status)]
    hv=trials['idx']
    use=membership[hv]&good(trials['m'],trials['a'])
    hits=trials['hit'].astype(bool)
    if screen!='hit':hits&=abs(trials['recovered_p']/trials['p']-1)<float(screen)/100.
    n=np.bincount(hv[use],minlength=len(stars))
    assert min(n[membership])>0
    valid=use&hits
    host=hv[valid].astype(int)
    area=np.log(10.)*np.log(dict(jupiter=4.,heavy=4.,all=20./.3)[projected])
    obs=Cloud(trials['m'][valid],trials['a'][valid],trials['p'][valid],trials['e'][valid],masses[host],np.zeros(len(host)),area/n[host],
                   host,fold[host],np.zeros(len(host),int)).check()
    # Catalogue 16th, median and 84th percentiles, lognormal approximation about each median.
    k=np.arange(len(events)).repeat(draws)
    target=arr(events,'idx').astype(int)[k]
    s=masses[target]
    mode=arr(events,'per_med')[k]
    def approx(label,clamp):
        v=arr(events,label+'_med')[k]
        lo=arr(events,label+'_minus')[k];hi=arr(events,label+'_plus')[k]
        sig=np.clip(.5*np.log(hi/np.maximum(1e-5,lo)),.0001,clamp)
        return v*np.exp(random.normal(size=len(k))*sig)
    p=approx('per',.3)
    m=approx('mass',.40)
    a=arr(events,'axis_med')[k]*(p/mode)**(2/3)
    wt=good(m,a).astype(float)
    norm=np.bincount(k,wt)
    assert min(norm)>0
    ev=Cloud(m,a,p,arr(events,'e_med')[k],s,np.zeros(len(k)),wt/norm[k],target,fold[target],np.zeros(len(k),int)).check()
    ev_keys=[r['hostname']+'_'+r['pl_index'] for r in events]
    return Data('CLS',ev,obs,ev_keys,k,np.zeros(len(events)),np.zeros(2),dict(sizes=np.bincount(fold[membership]),
                trial_mask=use,events=events,hits=hits),int(membership.sum()))

def run():
    scenarios=[('full',{}),('accurate',dict(screen='5')),('20_percent',dict(screen='20')),('known_only',dict(status='K')),
               ('primary_only',dict(primary=True)),('jupiter',dict(projected='jupiter')),('heavy',dict(projected='heavy'))]
    trials=load(D/'california_trials.npz')
    models=[];summaries=[]
    stars=read(D/'california.csv')
    for label,cfg in scenarios:
        data=cdata(**cfg)
        idx=data.flags['trial_mask']
        events=data.flags['events']
        x0=np.log10(trials['a']/(2.7*arr(stars,'m')[trials['idx']]))
        x1=np.log10(arr(events,'axis_med')/(2.7*arr(stars,'m')[arr(events,'idx').astype(int)]))
        for zone,x,low,hi in [('1-2','a',1.,2.),('2-4','a',2.,4.),('4-10','a',4.,10.),
                                ('inside','line',-.225,-.075),('at','line',-.075,.075),('outside','line',.075,.225)]:
            test=trials['a'] if x=='a' else x0
            obs=arr(events,'axis_med') if x=='a' else x1
            keep=idx&(test>=low)&(test<hi)
            n=int(sum(keep))
            summaries.append(dict(sample=label,zone=zone,nplanets=sum((obs>=low)&(obs<hi)),injections=n,
               detected=int(sum(trials['hit'][keep])),accurate=sum(abs(trials['recovered_p'][keep]/trials['p'][keep]-1)<.05),
               used=int(sum(data.flags['hits'][keep]))))
        pop=Joint(Likelihood(data))
        for feat in ('fixed','small_grains','grown_grains'):
            f=pop.template(feat,'all').report(interval=(label=='full' and feat=='fixed'))
            models.append(dict(case=label,**f,**data.info()))
        print(label,data.info()['events'],round(models[-3]['A'],3),round(models[-3]['doubling'],2),round(models[-2]['doubling'],2),flush=True)
        save(R/'cls_likelihood.csv',models);save(R/'cls_summary.csv',summaries)
if __name__=='__main__':run()
