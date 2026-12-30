"""Simultaneous A plus B-minus-A. A schedule-level absolute sky check.
Replay exact accepted draws, with additional positions at lagged epochs.
Errors are formal 2D errors per axis. All exported powers are forecasts.
"""
from profile_plan import *
import os,functools
from scipy.linalg import null_space
from scipy.stats import ncx2,chi2
from scipy.special import ndtr,ndtri
K=D/'profiles'/'sum'
LAGS=(0.,1./24,1.,3.,7.,30.,-1./24,-1.,-3.,-7.,-30.)
def table(file):
    with file.open() as fp:return list(csv.DictReader(fp))
def out(tag,z):
    K.mkdir(exist_ok=True,parents=True)
    p=K/(tag+'.csv')
    with p.with_suffix('.tmp').open('w',newline='') as fp:
        w=csv.DictWriter(fp,list(z[0]));w.writeheader();w.writerows(z)
    p.with_suffix('.tmp').replace(p)
def repeat(case,rep):
    # Reconstruct the resampling sequence without redrawing the posterior.
    n=24576
    base=table(H/f'plan_{case}_{rep}.csv')
    rng=np.random.default_rng(3131405+rep*31+list(stages).index(case))
    u=rng.random()
    weights=np.array([float(r['prob']) for r in base])
    cc=np.diff(np.r_[0,np.floor(np.cumsum(weights)*n+u).astype(int)])
    assert len(cc)==14 and cc.sum()==n
    assert all(int(r['n'])==a for r,a in zip(base,cc))
    t=dates()[0]
    tstart=field('rawsegSpline')[0][0]
    original,xy=epochs('rawsegSpline')
    all_times=np.concatenate([t+lag for lag in LAGS])
    p=np.r_[original[:2],all_times]
    W,A,B=[np.empty((n,len(LAGS),len(t),2)) for k in range(3)]
    planet=np.empty(n,bool);mcopy=np.zeros(n);mu=np.empty(n)
    head=0;eps=0.
    for row,k in zip(base,cc):
        if not k:continue
        j=int(row['j'])
        with np.load(STORE/(row['key']+'.npz'),allow_pickle=False) as f:
            w=f['w']
            q=np.searchsorted(np.cumsum(w/w.sum()),(np.arange(k)+rng.uniform())/k)
            pars=dict(zip(f['fields'],f['y'][q].T));X=f['x'][q]
        for i in range(0,k,512):
            r=slice(i,min(k,i+512));sl=slice(head+i,head+min(k,i+512))
            post={name:x[r] for name,x in pars.items()}
            pos,a,b,err=predict(j,post,X[r],tstart,p,xy)
            eps=max(eps,err)
            mt=post['mtot']*MJ;mb=post['mb'];frac=mb/mt;mu[sl]=frac
            if j&2:mcopy[sl]=post['frac']*(mb*(mt-mb)**2)**(1./3.)
            planet[sl]=bool(j&1)
            wide=pos+a-b
            for dest_arr,d in [(W,wide),(A,a),(B,b)]:
                dest_arr[sl]=(d*1.e3).reshape(-1,len(LAGS),len(t),2)
            # Save the wide orbit of A separately for use at the reference
            # and shifted observing times; W remains the wide B-A orbit.
            A[sl]-=W[sl]*frac[:,None,None,None]
            B[sl]+=W[sl]*(1.-frac)[:,None,None,None]
        head+=k
    assert head==n
    with np.load(profile_file(case,rep),allow_pickle=False) as src:
        assert np.all(planet==((src['model'].astype(int)&1)==1))
        old=np.stack([src['east'],src['north']],axis=-1)
        actual=B[:,0]-A[:,0]
        delta=np.max(abs(actual-actual[:,:1]-old))
        assert delta<2e-5,(case,rep,delta)
    # Recover individual orbital terms with no large constant carried
    # through the final projection. Repeat f=M_B / M_total for all dates.
    return W,A,B,planet,mcopy,delta,eps,mu


@functools.lru_cache(None)
def frames():
    z=table(D/'sum_frame.csv')
    t=dates()[0]
    for j,r in enumerate(z):
        assert float(r['lag'])==LAGS[j//len(t)] and int(r['i'])==j%len(t)
        assert abs(float(r['bjd'])-(t[j%len(t)]+float(r['lag'])))<1.e-8
    return np.array([[float(r[k]) for k in ('bjd','e','n')] for r in z]).reshape(len(LAGS),len(t),3)
def design(v,lag,mode):
    # Unknown position, drift and curvature on each axis, one parallax.
    # When the lag varies, fit separate relative drift as a sensitivity test.
    x=[LAGS.index(lag if 'alternate' not in mode or i%2==0 else -lag)for i in range(len(v))]
    y=frames()[x,v]
    t=(y[:,0]-y[:,0].mean())/365.25
    terms=[t**0,t]
    if mode!='linear':terms.append(t*t)
    if mode=='alternate_corrected':
        extra=(frames()[0,v,0]-y[:,0])/lag
        terms.append(extra)
    H=np.column_stack([np.kron(np.array(terms).T,np.eye(2)),y[:,1:].ravel()])
    Q=null_space(H.T).T
    assert len(Q)==2*len(v)-2*len(terms)-1 and len(Q)>=1
    assert max(abs(Q@H).ravel())<1.e-9
    np.testing.assert_allclose(Q@Q.T,np.eye(len(Q)),atol=1.e-11)
    return x,Q
@functools.lru_cache(None)
def probabilities(df):
    # Interpolate the power in signal-to-noise, verified against direct
    # values away from the grid. Above S/N=20 the tail is numerically 1.
    x=np.linspace(0,20,40001)
    a=chi2.isf(.01,df);y=ncx2.sf(a,df,x*x)
    z=np.linspace(.0012,20,1024)
    err=np.max(abs(ncx2.sf(a,df,z**2)-np.interp(z,x,y)))
    assert err<1.e-7 and abs(y[0]-.01)<1.e-12 and y[-1]>1.-1.e-12
    return x,y,err
def rms(b):return np.sqrt(np.sum(b*b,1))
def groupstat(x,g):
    return {k:float(v) for k,v in zip(g,np.quantile(x,[.5,.9,.99]))}
def evaluate(case,rep,quick=False):
    W,A,B,planet,mc,delta,eps,mu=repeat(case,rep)
    print('positions',case,rep,delta,eps,flush=True)
    response=A+W*mu[:,None,None,None]
    orbit=B-W*(1-mu[:,None,None,None])
    if case in ('response','steady'):assert np.max(abs(orbit))<1e-7
    if (~planet).any():assert np.max(abs(response[~planet]))<1e-7
    rows=[];summary=[]
    envelopes=[];sets=[]
    for pick in table(H/'risk'/'programs.csv'):
        if pick['program'] not in ('worst6','worst7'):continue
        for missing in (-1,int(pick['lost'])):
            v=[int(i) for i in pick['visits'].split() if int(i)!=missing]
            sets.append((pick['program'],missing,v))
    if quick:sets=sets[:1]
    for program,lost,v in sets:
        tests=[(0.,'quadratic'),(0.,'linear')]
        if program=='worst6' and lost<0:
            tests+=[(s,'quadratic')for s in LAGS[1:]]
            tests+=[(s,b)for s in (1.,3.,7.) for b in ('alternate','alternate_corrected')]
        if quick:tests=tests[:3]
        for lag,mode in tests:
            idx,Q=design(v,lag,mode)
            def project(d):return d.reshape(len(d),-1)@Q.T
            df=len(Q)
            xp,yp,err=probabilities(df)
            # Independent external measurement of A, relative B - A at t0.
            absc=A[:,idx,v]
            difference=B[:,0,v]-A[:,0,v]
            measured=project(absc+difference)
            planet_leak=project(response[:,idx,v]-response[:,0,v])
            # Transfer the purported B track to A with the opposite sign.
            twin=project(absc-orbit[:,idx,v]+difference)
            wide=project(W[:,0,v]-mu[:,None,None]*W[:,idx,v])
            sig=project(orbit[:,0,v])
            recover=project(orbit[:,idx,v])
            error_identity=np.max(abs(measured-wide-planet_leak-sig))
            assert error_identity<1.e-6
            assert np.max(abs(measured-twin-recover))<1.e-6
            if lag==0.:
                assert np.max(abs(planet_leak))<1.e-6
                assert np.max(abs(measured-project(B[:,0,v])))<1.e-6
                assert np.max(abs(twin-wide))<1.e-6
            key=dict(case=case,rep=rep,program=program,lost=lost,lag=lag,fit=mode,df=df)
            # RMS here is Euclidean norm OF ALL projected coordinates,
            # not a per-visit RMS. All figures in microarcseconds.
            store=dict(**key,replay=delta,match=eps,identity=error_identity,interp=err,
                    n=len(planet),nA=int(planet.sum()),nmass=int(((mc>0)&(mc<=13)).sum()))
            for name,z in [('wide',rms(wide)),('stellar',rms(planet_leak)[planet]),('satellite',rms(sig)),
                           ('copy',rms(twin)[planet]),('mass',mc)]:
                store.update(groupstat(z,[name+c for c in ('50','90','99')]))
            summary.append(store)
            for model,b,mask in [('drawn',measured,np.ones(len(mc),bool))]+(
                 [('planet_copy',twin,(mc>0)&(mc<=13.))] if case=='target' else []):
                assert mask.sum()>2000
                a=mask & planet;b0=mask & ~planet
                assert min(a.sum(),b0.sum())>500
                norm=rms(b);oracle=rms(recover)
                for sA,sR in [(10,10),(30,30),(50,30),(100,30),(30,100),(50,100),(100,100),(200,100),(100,200),(300,300)]:
                    total=np.hypot(sA,sR)
                    power=np.interp(norm/total,xp,yp)
                    rows.append(dict(**key,truth=model,sA=sA,sR=sR,combined=total,law='independent',
                        used=int(mask.sum()),withA=int(a.sum()),mean=power[mask].mean(),A=power[a].mean(),
                        noA=power[b0].mean(),p90=np.quantile(power[mask],.9),
                        oracle=ndtr(oracle[mask]/total-ndtri(.99)).mean(),
                        classify=ndtr(.5*oracle[mask]/total).mean()))
            # Required per-axis combined error at 50/80/90% average power.
            if case in ('target','shift','coupled') and lag==0.:
                mag=rms(measured)
                for desired in (.5,.8,.9):
                    lo=.0001;hi=1000.
                    for _ in range(35):
                        test=.5*(lo+hi);q=np.interp(mag/test,xp,yp).mean()
                        if q>desired:lo=test
                        else:hi=test
                    assert abs(q-desired)<1.e-4
                    envelopes.append(dict(**key,desired=desired,total=test,equal=test/np.sqrt(2.)))
    prefix=('pilot' if quick else 'run')+'_'+case+'_'+str(rep)
    out(prefix+'_info',summary)
    out(prefix+'_rates',rows)
    if envelopes:out(prefix+'_precision',envelopes)
    print(prefix,len(rows),len(summary),len(envelopes),flush=True)
if __name__=='__main__':
    tag=sys.argv[1]
    if tag=='test':evaluate('target',3,True)
    if tag=='run':
        i=int(os.environ['SLURM_ARRAY_TASK_ID'])
        evaluate(list(stages)[i%len(stages)],3+i//len(stages))
