"""Construct event integrals and survey quadrature separately. Natural logs are used in the population density."""
from dataclasses import dataclass
from functools import lru_cache
from shared import *
from scipy.special import logsumexp
from search import NPRIMARY,NNULL

@dataclass
class Cloud:
    q:np.ndarray
    a:np.ndarray
    p:np.ndarray
    e:np.ndarray
    m:np.ndarray
    z:np.ndarray
    w:np.ndarray
    host:np.ndarray
    fold:np.ndarray
    group:np.ndarray
    def slice(self,k):
        return Cloud(*(v[k] for v in vars(self).values()))
    def __len__(self):return len(self.a)
    def check(self):
        assert all(len(x)==len(self.a) and np.isfinite(x).all() for x in vars(self).values())
        assert min(self.q)>0 and min(self.m)>0 and min(self.a)>0 and min(self.w)>=0
        return self

@dataclass
class Data:
    name:str
    event:Cloud
    selection:Cloud
    keys:list
    owner:np.ndarray
    bg:np.ndarray
    const:np.ndarray
    flags:dict
    nstars:int
    def sub(self,fold):
        obs=self.event.fold==fold
        mask=self.selection.fold==fold
        use=np.unique(self.owner[obs])
        idx=np.searchsorted(use,self.owner[obs])
        return Data(self.name,self.event.slice(obs),self.selection.slice(mask),[self.keys[k] for k in use],idx,self.bg[use],
                     np.where(np.arange(len(self.const))==fold,self.const,0.),self.flags,self.flags['sizes'][fold])
    def info(self):
        return dict(survey=self.name,stars=self.nstars,events=len(self.keys),hosts=len(np.unique(self.event.host)),
              sky_or_target_0=self.flags['sizes'][0],sky_or_target_1=self.flags['sizes'][1],proposals=len(self.event),
              exposure_nodes=len(self.selection),twin_expected=sum(self.const),effective_area=self.selection.w.sum())

def ecc(e,power):
    return np.where((e>=0)&(e<.90),.9*(1+power)*(1.-e)**power/(1.-.1**(1+power)),0.)

def mass_scale(t,r,m,s):
    """Fixed spectroscopic mass function (or the equivalent photocenter constraint)."""
    new=t*np.cbrt((s/m)**2)
    for _ in range(2):new=t*np.cbrt(((s+new/MS)/(m+t/MS))**2)
    return new,axis(r,s,new)

@lru_cache(None)
def gbase():
    ev=read(D/'field_events.csv')
    v=load(D/'field_orbits.npz')
    np.testing.assert_array_equal(v['id'],np.array([int(r['source_id']) for r in ev]))
    return ev,v['theta']

def gdata(noise='residual',twin=.001,ecc_power=2.,draws=96,which=None,block=None,perturb=0.,
          include_shared=False,exclude_flags=False,case='both',jack=None,replicate=0,**opts):
    ev,draw=gbase()
    sizes=arr(read(D/'field_strata.csv'),'stars').astype(int)
    coverage=read(D/'schedules.csv')
    if opts.get('legacy'):
        links=[r for r in read(D/'legacy_links.csv') if r['extra']=='True']
        assert not any(v['selected']=='True' for v in links)
        sizes-=np.bincount(arr(links,'stratum').astype(int),minlength=12)
        ids={v['dr4'] for v in links}
        for t in coverage:
            if t['source_id'] in ids:t['overlap']='True'
    overlap=[int(t['star']) for t in coverage if t['overlap']=='True']
    # For intact injections the denominator is the retained schedule list (kept in the original cells).
    # The dark and twin denominators are each treated in their own experimental design.
    def prepare(name):
        trial=load(D/(name+'.npz'))
        idx=trial['stratum'].astype(int)
        ss=trial['star'].astype(int)
        counts=trial['counts'].copy()
        ok=np.ones(len(idx),bool)
        schedules=set(int(r['star']) for r in coverage)
        if name=='intact_intact':schedules={int(r['star']) for r in read(D/'intact_schedules.csv')}
        np.testing.assert_array_equal(counts,np.bincount([int(r['stratum']) for r in coverage if int(r['star']) in schedules],minlength=12))
        if not include_shared:
            ok&=~np.isin(ss,overlap)
            counts-=np.bincount([int(r['stratum']) for r in coverage if r['overlap']=='True' and int(r['star']) in schedules],minlength=12)
        if block is not None:ok&=(trial['block']==block)
        if jack is not None:ok&=(trial['block']!=jack)
        nb=1 if block is not None else 2 if jack is not None else 3
        area=trial['area']*sizes[idx]/counts[idx]/nb
        return {k:v[ok] for k,v in trial.items() if k!='counts'},area[ok]
    trial,area=prepare('field_'+noise if noise!='intact' else 'intact_intact')
    tw,at=prepare('twins_'+('residual' if noise=='intact' else noise))
    const=np.bincount(tw['stratum']%2,weights=twin*at/np.log(80),minlength=2)
    idx=trial['stratum'].astype(int)
    p,e,q,m=[trial[k].astype(float) for k in ('p','e','q','m')]
    # Dark injections are flat in ln period and ln companion mass, and uniform in eccentricity.
    w=area*(2./3)*ecc(e,ecc_power)
    a=axis(p,m,q)
    if perturb:
        s=m*np.exp(rng(622).normal(0,perturb,len(m)))
        q,a=mass_scale(q,p,m,s)
        m=s
    sel=Cloud(q,a,p,e,m,np.zeros(len(p)),w,trial['star'].astype(int),idx%2,idx).check()
    keep=np.ones(len(ev),bool)
    if exclude_flags:keep&=(arr(ev,'ipd_frac_multi_peak')<2)&np.array([r['rv_assumed_sb2']=='False' and r['unreliable_astrometry']=='False' for r in ev])
    s=arr(ev,'stratum').astype(int)
    star=arr(ev,'host_msun')
    ld,lt=[np.column_stack([arr(ev,k+'_'+str(i)) for i in range(2)]) for k in ('dark_log','twin_log')]
    if which is not None:
        ld[:,1-which]=-np.inf
        lt[:,1-which]=-np.inf
    lm=logsumexp(ld,axis=1)
    mix=np.exp(ld[:,0]-lm)
    twinratio=np.exp(np.clip(logsumexp(lt,axis=1)-lm,-700.,700.))
    # Stratified resampling of the two independent integrations. Both cover the same interim prior.
    N=len(ev)
    u=rng('importance',replicate)
    ix=(np.arange(draws)[None,:]+u.random((N,draws)))/draws
    run=(ix>=mix[:,None]).astype(int)
    pts=u.integers(0,draw.shape[-1],size=(N,draws))
    ii=np.arange(N)[:,None]
    p,e,q=(t.ravel().astype(float) for t in draw[ii,run,:,pts].transpose(2,0,1))
    owner=np.arange(N).repeat(draws)
    m=star[owner]
    a=axis(p,m,q)
    if perturb:
        new=m*np.exp(u.normal(0,perturb,len(m)))
        q,a=mass_scale(q,p,m,new)
        m=new
    w=2/3*np.log(25.)*np.log(80.)*ecc(e,ecc_power)/draws
    event=Cloud(q,a,p,e,m,np.zeros_like(p),w,owner,s[owner]%2,s[owner]).check()
    bg=twin*twinratio+np.exp(np.maximum(-700,np.log(2 if which is None else 1)-lm))
    keys=[r['source_id'] for r in ev]
    if not keep.all():
        use=keep[owner];event=event.slice(use)
        owner=np.cumsum(keep)[owner[use]]-1
        keys=[keys[i] for i in np.flatnonzero(keep)]
        bg=bg[keep]
    flags=dict(sizes=[sizes[::2].sum(),sizes[1::2].sum()],trial=trial,tw=tw,tw_weight=twin*at/np.log(80.))
    return Data('Gaia',event,sel,keys,owner,bg,const,flags,int(sizes.sum()))

@lru_cache(None)
def rbase():
    rows=read(D/'rv_stars.csv')[:1167]
    ma=read(R/'masses.csv')
    raw=load(R/'mass_samples.npz')
    np.testing.assert_array_equal(raw['planet'],[r['planet'] for r in ma])
    sim=load(R/'search_primary.npz')
    assert len(sim['star'])==len(rows)*(NPRIMARY+NNULL)
    lim=by(read(R/'calibration.csv'),'channel')
    return rows,ma,raw,sim,{k:float(v['threshold']) for k,v in lim.items()}

def rdata(response='signal',mass_draw='adopted',membership='plot',ecc_power=2.,draws=128,blocks=4,
          survey=None,drop=None,exact_m=False,full_host=False,replicate=0,omit=None,**opts):
    rows,ma,raw,sim,lim=rbase()
    if opts.get('correlated'):
        sim=load(R/('search_primary_intact.npz' if opts.get('intact') else 'search_primary_corr.npz'))
        lim={k:float(v['threshold']) for k,v in by(read(R/'correlated_calibration.csv'),'channel').items()}
    scale=arr(rows,'msun')
    survey_tags=np.array([r['primary'] for r in rows])
    z=np.clip(arr(rows,'feh'),-1.,.50)
    primary=np.array([['AAT','CLS','HARPS'].index(v) for v in survey_tags])
    fold=np.zeros(len(rows),int)
    for k in range(3):
        ii=np.flatnonzero(primary==k)
        fold[rng('holdout',k).permutation(ii)]=np.arange(len(ii))%2
    targets=np.ones(len(rows),bool) if full_host else (scale>=.60)&(scale<=1.40)
    if survey is not None:targets&=survey_tags==survey
    if drop is not None:targets&=survey_tags!=drop
    if omit:targets&=~np.array([r['host'] in omit for r in rows])
    limq=(sim['minimum']>=.3)&(sim['minimum']<20.)
    ok=targets[sim['star']]&(sim['group']>0)&limq
    assert NPRIMARY%blocks==0
    ok&=((sim['trial']-NNULL)<NPRIMARY//blocks)
    if response=='signal':hit=sim['signal']>10
    elif response=='screen99':hit=sim['signal']>opts['limit99']
    elif response=='any_rv':hit=sim['rv_stat']>lim['rv']
    elif response=='ideal':hit=np.ones(len(ok),bool)
    else:
        channel,eps=response.split('_')
        hit=(sim[channel+'_stat']>lim[channel])&(abs(sim[channel+'_p']/sim['p']-1.)<=float(eps)/100.)
    sim_ok=ok&hit
    host=sim['star'][sim_ok].astype(int)
    q,a,p,e=[sim[k][sim_ok].astype(float) for k in ('q','a','p','e')]
    m=scale[host]
    if not exact_m:
        new=m*np.maximum(.65,1.+.05*rng('rvhost',25).normal(size=len(m)))
        q,a=mass_scale(q,p,m,new)
        m=new
    area=np.log(10.)*np.log(40./.3)/(NPRIMARY//blocks)
    selection=Cloud(q,a,p,e,m,z[host],area*ecc(e,ecc_power),host,fold[host],primary[host]).check()
    em=raw[mass_draw]
    if opts.get('external') is not None:
        em=em.copy()
        for i,r in enumerate(ma):
            if r['planet'] in opts['external']:em[i]=opts['external'][r['planet']][:len(em[i])]
    cut=em if opts.get('reselect') else raw['adopted']
    reference=by(read(D/'anchors.csv'),'planet')
    keep=[]
    excludes=[]
    report=by([r for r in read(R/'real_periods.csv') if r['role']!='raw'],'planet') if membership in ['rv05','rv20'] else {}
    for i,r in enumerate(ma):
        star=int(r['star'])
        if not targets[star]:continue
        default=r['role']=='plot'
        if membership=='snapshot':default=r['snapshot']=='1'
        elif membership=='extended':default=True
        if not default:continue
        if opts.get('restrict') is not None and r['planet'] not in opts['restrict']:continue
        if membership=='stable' and r['rv_ok']!='1':continue
        if membership=='strict' and r['method']!='inclination_fit':continue
        if membership=='clean' and reference[r['planet']]['clean']!='1':continue
        if report and report[r['planet']]['rv_sub_'+membership[2:]]!='1':continue
        med=np.median(cut[i,:6,:],axis=1)
        q,a,e,b=med[[1,2,4,5]]
        if membership not in ('edges',) and not (1<=a<10 and .3<=b<20 and q<40 and e<.9):
            excludes.append(r['planet']);continue
        if membership=='edges' and r['planet']=='HD 20782 b':continue
        keep.append(i)
    use=np.array(keep,dtype=int)
    ev=em[use].astype(float)
    keys=[ma[i]['planet'] for i in use]
    idx=np.array([int(ma[i]['star']) for i in use])
    assert len(keys)
    # Stratified draw thinning. Use the complete conditional sample when a boundary leaves little support.
    u=rng('thin',replicate)
    chosen=[]
    for j,vals in enumerate(ev):
        p,q,a,m,e,b=vals[:6]
        valid=(a>=1.)&(a<10.)&(q>=.30)&(q<=40.)&(e<.90)&(b>=.3)&(b<20)
        indices=np.flatnonzero(valid)
        if not len(indices):raise ValueError((keys[j],mass_draw,'zero support'))
        chosen.append(indices[np.floor((np.arange(draws)+u.random(draws))*len(indices)/draws).astype(int)])
    owner=np.arange(len(keys)).repeat(draws);host=idx[owner]
    v=ev[owner,:,np.asarray(chosen).ravel()]
    p,q,a,m,e,mini=v[:,:6].T
    if exact_m:
        q,a=mass_scale(q,p,m,scale[host]);m=scale[host]
    # RV uncertainty is represented by a local likelihood in ln P, ln K and e. The Jacobian maps to ln q.
    jac=1.-(2/3)*q/(MS*m+q)
    wt=ecc(e,ecc_power)/jac/draws
    if mass_draw=='reference':wt=np.ones(len(q))/draws/jac
    event=Cloud(q,a,p,e,m,z[host],wt,host,fold[host],primary[host]).check()
    return Data('RV',event,selection,keys,owner,np.zeros(len(keys)),np.zeros(2),dict(sizes=np.bincount(fold[targets]),
               excluded=excludes,selected=sim_ok,targets=targets),targets.sum())
