"""Joint CD−35 2722 fits with a physically limited, optically dark satellite.
An explicit outlier mixture compares the same measurements across all hypotheses.
"""
from projection import *
def setups2():
    return [('paired',[0,1],(.1,.1),.15,True,False,False),
        ('first_loose',[0,1],(3.,.1),.15,True,False,False),
        ('second_loose',[0,1],(.1,3.),.15,True,False,False),
        ('both_loose',[0,1],(3.,3.),.15,True,False,False),
        ('both_mid',[0,1],(1.,1.),.15,True,False,False),
        ('scans',[],.1,.15,False,False,False),
        ('noG',[],.1,.15,True,False,False),
        ('only1',[0],.1,.15,True,False,False),
        ('only2',[1],.1,.15,True,False,False),
        ('paired_heavier',[0,1],(.1,.1),.15,True,False,True),
        ('grouped_loose',[0,1],(3.,3.),.15,True,True,False),
        ('noG_group',[],.1,.15,True,True,False)]
def efrac(p,g,mb,kind):
    # RV-derived minimum fractions of the total B-side mass on the common plane.
    out=np.zeros(len(p))
    for j in range(0 if kind=='null' else len(kind)):
        P=p[:,j];e=p[:,2] if j==0 else P*0.
        K=np.linalg.norm(g[:,2*j:2*j+2],axis=1)
        out+=K*P*86400./(TAU*AU)*np.sqrt(1.-e*e)/np.cbrt(np.maximum(1.,mb)/MJ*(P/YR)**2)
    return out
def prior_norm(kind,massive,rep):
    # The K, P, e and mass priors are conditioned jointly on total added q<=0.1.
    # Include the resulting normalization when reporting joint evidence.
    if kind=='null':return 1.
    u=qmc.Sobol(8,scramble=True,seed=718031+rep).random_base2(18)
    m=(37. if massive else 31.)+8*ndtri(u[:,0])
    M=(.48 if massive else .43)+.05*ndtri(u[:,7])
    ok=(m>5)&(m<90)&(m/MJ/M<.35)&(M>.12)&(M<.9)
    p=np.c_[150.*(200./150.)**u[:,1],60.*2**u[:,2],u[:,3]*(.6 if kind[0]=='E' else 0.)]
    g=np.c_[np.sqrt(-2.*np.log(u[:,4]))*250.,np.zeros(len(u)),np.sqrt(-2.*np.log(u[:,5]))*120.,np.zeros(len(u))]
    f=efrac(p,g,m,kind)
    return np.sqrt(np.maximum(0.,1.-(11.*f[ok])**2)).mean()
def trial(i,power=18):
    cases=setups2();case=cases[i%len(cases)];rep=i//len(cases)
    name=case[0];z=data(case);seed=117731+rep
    n=2**power
    v=qmc.Sobol(11,seed=seed,scramble=True).random_base2(power)
    rng=np.random.default_rng(639001+i)
    out=[];mom=[]
    for kind in ['null','E','CC','EC']+(['C'] if name in ('paired','first_loose','second_loose','both_loose','scans','noG') else []):
        u=v.copy()
        with np.load(path(kind,rep)) as a:
            nn=len(a['x'])
            ix=np.concatenate([rng.permutation(nn) for _ in range(int(np.ceil(n/nn)))])[:n]
            p=a['x'][ix];g=a['g'][ix]
        mb=(37. if z['massive'] else 31.)+8.*ndtri(u[:,1])
        f0=efrac(p,g,mb,kind)
        cap=np.sqrt(np.maximum(0.,1.-(11.*f0)**2))
        norm=prior_norm(kind,z['massive'],rep)
        # Include both poles and concentrate extra draws near the allowable mass limit
        # in the low-error fits. Analytic Jacobian recovers the isotropic inclination.
        tilt=2.5 if name.startswith('paired') and kind!='null' else 1.
        a=2.*u[:,9]-1.;b=1.-abs(a)
        u[:,9]=.5*(1.+np.sign(a)*cap*(1.-b**tilt))
        jac=cap*tilt*b**(tilt-1.)
        logj=np.log(np.maximum(1.e-300,jac))-np.log(norm)
        mats=[];idx=[];lw=[];lc=[]
        for low in range(0,n,2048):
            sl=slice(low,low+2048)
            w,c,m,ids=weights(z,u[sl],(p[sl],g[sl]),kind,low==0)
            mats.append(m);idx.append(ids+low);lw.append(w+logj[ids+low]);lc.append(c)
        tab=np.vstack(mats);idx=np.concatenate(idx)
        lnL=np.concatenate(lw);vc=np.concatenate(lc)
        w=lnL+vc;logZ=logsumexp(w);wt=np.exp(w-logZ)
        post=tab[:,20]
        assert np.max(post[wt>1.e-24])<=1./11.+1.e-8
        pm=tab[:,9]
        q=dict(case=name,rep=rep,kind=kind,n=n,n_bound=len(idx),seed=seed,tilt=tilt,prior_norm=norm,
           RV_prior_accept=cap.mean(),ast_logz=logsumexp(lnL)-np.log(n),logz=logZ-np.log(n),
           uniform_e=logsumexp(w+np.log(.49/pm))-np.log(n),ess=1./(wt@wt),max_share=wt.max())
        out.append(q)
        for k in ('mtot','mb','a','ewide','alpha','P','P2','K','ms','chi','cosi','ve','vn','plx','z','vz'):
            a=tab[:,FIELDS.index(k)]
            if k=='cosi':a=np.rad2deg(np.arccos(abs(a)))
            ixsort=np.argsort(a);ww=wt[ixsort]
            vals=np.interp([.05,.16,.5,.84,.95],ww.cumsum()-.5*ww,a[ixsort])
            mom.append(dict(case=name,rep=rep,model=kind,parameter=k if k!='cosi' else 'folded_inclination',
                 **dict(zip(['q05','q16','q50','q84','q95'],vals))))
        if name in ('paired','first_loose','second_loose','both_loose','both_mid','noG','only1','only2','scans'):
            take=rng.choice(len(wt),size=6144,p=wt)
            writep(F/('physical_%s_%s_%s.npz'%(name,kind,rep)),meta=tab[take],x=p[idx[take]],g=g[idx[take]])
        print(name,kind,round(q['logz'],4),round(q['ess'],1),round(q['max_share'],5),flush=True)
    save('capped_%02d.csv'%i,out)
    save('capped_parameters_%02d.csv'%i,mom)
if __name__=='__main__':trial(*[int(s) for s in sys.argv[1:]])

