"""Aggregate independent SMC runs. All primary draws come from seismic or expanded giant priors."""
from analyse import *
import model as definitions
def probfraction(star,kind,light):
    est=[]
    for seed in [387,878]:
        sampler=qmc.Sobol(15,seed=seed)
        good=0;ntot=0
        for _ in range(16):
            u=sampler.random(8192)
            m=massprior(u[:,0],*M0[star])
            i=elements(u[:,1:8],True);o=elements(u[:,8:])
            selection=hierarchy(i,o,m)>1 if kind=='H' else np.ones(len(u),bool)
            if light=='ms':
                selection&=o[1]<m
                if kind=='H':selection&=i[1]<m
            good+=selection.sum();ntot+=len(u)
        est.append(good/ntot)
    return np.mean(est),np.ptp(est)
def epoch_rv(m,u,t):
    h,i,o=m.calc(u)
    def reflex(el,host):
        p,m2,e,M=el[:4];A,B,N=basis(el);ar,b=geometry(el,host)
        E=solve(M[:,None]+(TWOPI/p)[:,None]*t,e[:,None])
        c=np.cos(E);s=np.sin(E)
        return (G_AU*TWOPI*ar*b/p)[:,None]*(-A[2,:,None]*s+(B[2]*np.sqrt(1-e**2))[:,None]*c)/(1-e[:,None]*c)
    return reflex(o,h+(i[1] if m.di else 0))+(reflex(i,h) if m.di else 0.)
def combine(star,kind,light,case,early=False):
    M0[star]=(.95,.20) if case=='directlow' else MS[star]
    definitions.INNER_MIN=.03 if case=='direct30' else .005
    label=f'{star}{kind}_{light}'
    mo=Model(star,kind,light,uncorr=(case=='directzero'),rho=0. if case=='directrho' else .25)
    if case=='directfree':mo.setup_rv('free')
    elif case=='directrvs':mo.setup_rv(skip=mo.ins!='GaiaRVS')
    elif case in ('direct','direct30','directdeep','directlow','directzero','directrho'):pass
    else:raise ValueError(case)
    files=sorted(Path('runs').glob(case+'_'+label+'_*.npz'))
    if not files and early:return [],[],[],[]
    assert early or len(files)==3,label
    frac,err=probfraction(star,kind,light)
    U=[];checks=[];Z=[];rng=np.random.default_rng(303)
    for f in files:
        d=np.load(f)
        u=d['u']
        assert np.max(abs(mo(u[:64])-d['ll'][:64]))<2.e-7
        h,i,o=mo.calc(u)
        Z.append(float(d['z'])-np.log(frac))
        checks.append(dict(job=label,mode=case,seed=f.stem.split('_')[-1],n=len(u),ncall=int(d['ncall']),prior_fraction=frac,prior_diff=err,logZ=Z[-1],m50=np.median(o[1]),P50=np.median(o[0]),m_inner50=np.median(i[1]) if i else np.nan))
        U.append(u)
    X=np.vstack(U)
    w=np.repeat(normw(np.array(Z)),len(U[0]))/len(U[0])
    z=logsumexp(Z)-np.log(len(Z))
    batches=np.array_split(X,len(X)//512)
    if case in ('directfree','directrvs'):
        mo.setup_rv()
    pars=[params(mo,u,rng) for u in batches]
    field={k:np.concatenate([b[0][k] for b in pars]) for k in pars[0][0]}
    la,lr,al,v=[np.concatenate([b[k] for b in pars]) for k in (1,2,3,4)]

    vals=[]
    def out(tag,delta=0.):
        lwt=np.log(w)+delta
        ww=normw(lwt)
        row=dict(job=label,case=case,test=tag,logZ=z+logsumexp(lwt),
                seed_range=np.ptp(Z),overlap=min(1.,(w@w)/(ww@ww)),largest_weight=ww.max())
        for k,x in field.items():
            if k in ('gamma','APOGEE','RAVE','jit') and (case not in ('direct','directdeep') or tag!='base'):continue
            if k in ('astscale','pi') and tag!='base':continue
            stats(row,k,x,ww)
        for k in ('out_m','out_P','out_inc'):
            row[k+'_q025'],row[k+'_q975']=q(field[k],ww,(.025,.975))
        for cut in (.08,1.,1.4,3.):row['prob_out_below_'+str(cut)]=ww@(field['out_m']<cut)
        row['prob_out_above_80yr']=ww@(field['out_P']>80.)
        if kind=='H':
            row['frac_i_under20mj']=ww@(field['in_m']<20./1047.35)
            row['frac_i_under80mj']=ww@(field['in_m']<80./1047.35)
            row['frac_i_a0_NSS']=ww@((field['in_a0']>.1345)&(field['in_a0']<.2144))
            row['frac_i_a0_lt05']=ww@(field['in_a0']<.05)
            row['frac_i_NSS']=ww@((abs(field['in_a0']-.174446)<.0399)&(abs(field['in_P']*DAYS-1654.91)<140)&(abs(field['in_e']-.64085)<.284))
        if tag in ('cap60','mass_order'):row['logZ']=np.nan
        if light=='ms':
            row['unphysical_flux']=ww@((field['out_beta']>=1.) | (field.get('in_beta',0.)>=1.))
        vals.append(row)
    out('base')
    if case=='direct':
        def test(name,**kw):
            mo.setup_rv(**kw)
            if name=='field':
                mo.vt=mo.vt-np.array([dict(APOGEE=.009,RAVE=-.329,GaiaRVS=0.)[x] for x in mo.ins])
            lm=np.concatenate([logsumexp(mo.spec(v0),axis=1) for v0 in np.array_split(v,len(batches))])
            out(name,lm-lr)
        test('floor2',factor=2.)
        if star==12:
            test('broad',off='broad');test('field')
            test('no_early_APO',skip=(mo.ins=='APOGEE')&(mo.tr< -5.15))

        mo.setup_rv()
        if light=='ms' and kind=='L':
            # Extreme limit of a fully blended optical velocity, same light weighting as G.
            h,i,o=mo.calc(X)
            vl=v*(1-beta(o[1],star)*(h+o[1])/o[1])[:,None]
            out('blended_RV',np.concatenate([logsumexp(mo.spec(vv),axis=1) for vv in np.array_split(vl,len(batches))])-lr)
        for nm,kw in [('uncorrected',dict(uncorr=True)),('independent',dict(rho=0)),('common',dict(common=True))]:
            t=Model(star,kind,light,**kw)
            out(nm,t.astro(al)[0]-la)
        if light=='dark':
            ok=field['out_m']<field['m1']
            if kind=='H':ok&=field['in_m']<field['m1']
            out('mass_order',np.where(ok,0.,-np.inf))
        out('cap60',np.where(field['out_P']<60,0.,-np.inf))
    idx=resample(np.arange(len(w)),w,2048,rng)
    sample=pd.DataFrame({k:v[idx] for k,v in field.items() if k in ['out_P','out_m','in_P','in_m','in_a0','out_a0','out_inc','out_e']})
    if case=='direct':sample.to_csv('results/'+label+'_draws.csv.gz',index=False,float_format='%.7g',compression={'method':'gzip','mtime':0})
    fc=[]
    if case=='direct' and light=='dark':
        years=np.arange(2026.5,2031.51,.25)
        curves=epoch_rv(mo,X,years-2017.5)
        for j,t in enumerate(years):
            ent=dict(job=label,year=t)
            stats(ent,'delta_v_',curves[:,j]-curves[:,2],w)
            ent['fraction_rising']=w@(curves[:,j]>curves[:,2]) if t!=2027. else np.nan
            fc.append(ent)
    print(label,case,len(Z),round(z,3),np.round(Z,2),round(vals[0]['out_m50'],3),round(vals[0]['out_P50'],2),flush=True)
    return vals,checks,fc,[]
if __name__=='__main__':
    early='--early' in sys.argv
    out=[];logs=[];fcs=[]
    Path('results').mkdir(exist_ok=True)
    for star in (12,17):
        for light in ('dark','ms'):
            for kind in (['L','H'] if star==12 else ['L']):
                for case in (['direct','directfree','directrvs']+(['directdeep'] if '--deep' in sys.argv else [])+(['direct30'] if kind=='H' else []) if star==12 and light=='dark' else ['direct']+(['directlow','directzero','directrho'] if '--host' in sys.argv and star==17 and light=='dark' else [])):
                    a,b,c,_=combine(star,kind,light,case,early)
                    out+=a;logs+=b;fcs+=c
    for name,tab in [('joint',out),('seeds',logs),('velocity_forecast',fcs)]:
        pd.DataFrame(tab).to_csv('results/'+name+'.csv',index=False,float_format='%.9g')
