"""Compressed fitted-orbit validation and design power. This is not the primary unbinned likelihood."""
from likelihood import *
from scipy.stats import norm
import sys
def bins(m,q,p):
    a=axis(p,m,q)
    return dict(a=a,p=p,q=q,m=m,x=np.log10(a/(2.7*m)))
def btags(x,field=True):
    # Observed coordinates. Use fitted masses and periods for the independent astrometric survey.
    j=np.searchsorted([.8,1.],x['m'],side='right')
    v=np.searchsorted([8.,13.] if field else [.5,2.,5.,10.],x['q'],side='right')
    k=np.searchsorted(np.arange(-6,7)*.075,x['x'],side='right')
    return 14*(5*j+v)+k
def arrbins(t):
    data=t.data
    if data.name=='Gaia':
        info=read(D/'field_events.csv')
        fitted=data.flags['trial'];tw=data.flags['tw']
        measured=bins(arr(info,'host_msun'),arr(info,'mass_mj'),arr(info,'days'))
        sim=bins(fitted['m'],fitted['fitq'],fitted['fitp'])
        other=bins(tw['m'],tw['fitq'],tw['fitp'])
        contaminant=data.flags['tw_weight']
    else:
        st,ma,z,sv,_=rbase()
        sample=by(ma,'planet')
        ij=np.array([int(sample[k]['key']) for k in data.keys])
        mc=arr(st,'msun')
        m=mc[[int(sample[k]['star']) for k in data.keys]]
        v=z['adopted'][ij]
        measured=bins(m,np.median(v[:,5],axis=1),np.median(v[:,0],axis=1))
        use=data.flags['selected']
        sim=bins(mc[sv['star'][use]],sv['minimum'][use],sv['p'][use])
        other={k:np.empty(0) for k in measured}
        contaminant=np.empty(0)
    return measured,sim,other,contaminant

class Compressed:
    """Binned expectations and nuisance scores from the same selected injection ensemble."""
    def __init__(self,t):
        self.t=t;self.field=t.data.name=='Gaia'
        self.null=t.fit()
        self.w=t.base(self.null.b)[t.ne:]
        self.obs,self.mock,self.tw,self.contam=arrbins(t)
        self.kk=btags(self.mock,self.field)
        self.ng=3*5*14
        add=lambda j,w:rowsum(w,j,self.ng)
        self.bg=add(btags(self.tw,self.field),self.contam)
        self.y=np.bincount(btags(self.obs,self.field),minlength=self.ng)
        self.dark=add(self.kk,self.w)
        self.mu=self.dark+self.bg
        self.use=self.mu>0
        self.nu=sum(self.dark)
        self.D=np.array([add(self.kk,self.w*v) for v in t.X[t.ne:].T]).T
        inv=np.zeros_like(self.mu)
        inv[self.use]=1/self.mu[self.use]
        self.iw=inv
        self.H=np.linalg.pinv((self.D.T*inv)@self.D,rcond=1e-10)
    def template(self,feat,band):
        h=halo(self.t.data.selection,feat,band,WIDTH)
        f=rowsum(self.w*h,self.kk,self.ng)
        adj=self.H@(self.D.T@(self.iw*f))
        efficient=self.iw*(f-self.D@adj)
        return f,efficient
    def coarse(self):
        rows=[];other=[]
        for key,edges in dict(a=[.7,1.,1.5,2.,2.7,3.5,5.,7.,10.],p=[200.,365.,600.,900.,1100.,1300.,1500.,1700.,2000.,2500.,4000.,7000.],
                   x=np.array([-.375,-.225,-.075,.075,.225,.375]),q=([6.,8.,10.,12.,15.,18.] if self.field else [.5,1.,2.,5.,10.]),
                   m=[.7,.8,.9,1.,1.1,1.2,1.3]).items():
            edges=np.r_[-np.inf,edges,np.inf]
            def counts(arr,wt=None):return np.histogram(arr[key],edges,weights=wt)[0]
            obs=counts(self.obs)
            dark=counts(self.mock,self.w)
            tw=counts(self.tw,self.contam);mu=dark+tw
            for j,(val,u) in enumerate(zip(obs,mu)):
                rows.append(dict(survey=self.t.data.name,axis=key,lo=edges[j],hi=edges[j+1],observed=val,expected=u,
                      dark=dark[j],twins=tw[j],standardized=(val-u)/np.sqrt(max(1.,u))))
            other.append(dict(survey=self.t.data.name,axis=key,bins=sum(mu>=5),
              pearson=np.sum((obs[mu>=5]-mu[mu>=5])**2/mu[mu>=5]),largest_abs_residual=np.max(abs(obs-mu)/np.sqrt(np.maximum(1,mu)))))
        return rows,other

def design(fam,feat,band):
    f=[];scores=[];Y=[];mu=[];dark=[];bg=[];obj=[];n=len(fam)
    for t in fam:
        x,eff=t.template(feat,band)
        use=t.use
        f.append(x[use]);scores.append(eff[use]);Y.append(t.y[use]);mu.append(t.mu[use])
        dark.append(t.dark[use]);bg.append(t.bg[use])
    h=np.concatenate(scores);m0=np.concatenate(mu);data=np.concatenate(Y)
    info=m0@(h*h)
    def expected(A):
        # Keep expected dark counts fixed within survey to isolate information about shape.
        return np.concatenate([b+(d+A*r)*sum(d)/sum(d+A*r) for b,d,r in zip(bg,dark,f)])
    return h,m0,expected,data,info

def run():
    # These data are observed-orbit proxies for a power exercise. No truth coordinates enter the binned score.
    both=[Compressed(Likelihood(gdata(draws=256))),Compressed(Likelihood(rdata(blocks=1,draws=256)))]
    stats=[];audit=[]
    for t in both:
        r,v=t.coarse()
        stats.extend(r);audit.extend(v)
    save(R/'predictive_bins.csv',stats);save(R/'predictive_check.csv',audit)
    power=[];null=[];pilot=[]
    scenarios=[('fixed','planet'),('small_grains','planet'),('grown_grains','planet'),('delay','planet'),('inward','planet'),
        ('fixed','heavy'),('fixed','jupiter'),('small_grains','jupiter'),('fixed','common')]
    gen=rng('poisson-test',11)
    start=time.monotonic()
    for feat,band in scenarios:
        for fam in [both[:1],both[1:],both]:
            label='+'.join(t.t.data.name for t in fam)
            if band=='jupiter' and label!='RV':continue
            h,mu,expected,data,I=design(fam,feat,band)
            if I<1.e-10:continue
            h=h/np.sqrt(I)
            def simulate(means,n):
                return (gen.poisson(means,(n,len(means)))-mu)@h
            cal=simulate(mu,3000)
            emp=simulate(mu,3000)
            th=np.quantile(cal,.95)
            null.append(dict(survey=label,feature=feat,band=band,n_cells=len(mu),mu=sum(mu),observed=sum(data),
                    information=I,observed_score=(data-mu)@h,critical=th,false_positive=np.mean(emp>th),null_std=np.std(emp)))
            for a in [.5,1.,2.]:
                alt=expected(a)
                target=(alt-mu)@h
                sd=np.sqrt(alt@(h*h))
                test=simulate(alt,2400)
                P=np.mean(test>th)
                ratio=((norm.ppf(.95)+sd*norm.ppf(.8))/max(1.e-10,target))**2
                power.append(dict(survey=label,feature=feat,band=band,A=a,meanshift=target,sd=sd,power=P,
                  mc_se=np.sqrt(P*(1-P)/len(test)),normal_80pct_multiplier=max(1.,ratio),alternative=len(test),
                  null_calibration=len(cal),null_test=len(emp)))
            if label=='Gaia+RV':
                print(feat,band,'I',round(I,2),'power',round(power[-2]['power'],3),'elapsed',round(time.monotonic()-start,1),flush=True)
        save(R/'power.csv',power);save(R/'null_calibration.csv',null)
    # Blind location search uses a common residual point process. Each draw is reused across every trial position.
    r0=np.geomspace(1.7,3.8,15);slopes=[-1.,-.5,0.,1./3,2./3,1.,1.5,2.,2.5]
    matrix=[];params=[]
    for alpha in slopes:
        for r in r0:
            h,mu,expected,data,I=design(both,'law_%.8f_%.7f'%(r,alpha),'planet')
            if I<1.e-10:continue
            matrix.append(h/np.sqrt(I));params.append((r,alpha))
    X=np.column_stack(matrix)
    h0=(data-mu)@X
    sim=(gen.poisson(mu,(4096,len(mu)))-mu)@X
    maxima=np.max(sim,axis=1)
    for j,(r,alpha) in enumerate(params):
        pilot.append(dict(r0=r,alpha=alpha,score=h0[j],pointwise_null=(1+sum(sim[:,j]>=h0[j]))/(1+len(maxima)),
         grid_null=(1+sum(maxima>=h0[j]))/(1+len(maxima)),n_scanned=X.shape[1],draws=len(maxima)))
    save(R/'location_scan.csv',pilot)
    print(max(pilot,key=lambda z:z['score']),flush=True)
if __name__=='__main__':run()
