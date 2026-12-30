"""Add DR17 APOGEE velocities of J1351 A to the two Gaia tracks.

Replay the RV-guided orbit bank, keeping the sign of the long orbit
and the sign of the stellar reflex orbit the same for both instruments.
Marginalize separate spectrograph zero points. Profile no new period
from the three infrared visits. The original Gaia-only integral is
reproduced for the same weights before predicting the independent data.
"""
from host_guided import *
from numpy.polynomial.legendre import leggauss
XDIR=P/'sloan'
def signs(rv,x):
    def at(v):
        if hasattr(rv,'linear'):return logsumexp(rv.linear.terms(rv.y-v),axis=1)-rv.ref
        return rv.one(v)-rv.ref
    return np.column_stack([at(x),at(-x)])
def meanlog(x):return logsumexp(x,axis=1)-np.log(x.shape[1])
class Signed:
    def __init__(self,h):
        self.rv=h.rv;self.n=h.rv.n;self.t=h.rv.t
        self.z=signs(h.rv,h.long)
        assert max(abs(meanlog(self.z)-h.r0))<1.e-6
        self.tested=False
    def both(self,L,F):
        rv=self.rv;self.v=np.c_[signs(rv,L+F),signs(rv,L-F)]
        c=meanlog(self.v)
        if not self.tested:
            self.tested=True
            assert max(abs(c[:40]-rv.both(L[:40],F[:40])))<1.e-6
            rv.test(L[:3]+F[:3])
        return c
def offset(y,s,vel):
    # Analytic marginalization of a velocity offset with the same
    # (flat) measure in each model. Keep the normalization for tests
    # with a mixture over the nuisance dispersion.
    d=y-vel
    w=s**-2
    h=np.sum(d*w,axis=-1)/w.sum()
    a=d-h[...,None]
    b=-np.log(s).sum()-.5*np.log(w.sum())
    return b-.5*np.sum(w*a*a,axis=-1)
class AP:
    def __init__(self):
        data=rd(XDIR/'sdss_visits.csv')
        assert len(data)==3
        c=lambda k:np.array([float(r[k])for r in data])
        self.t=c('tRC')/Y-7.5
        self.width=c('span')/(86400.*Y)
        self.raw=c('v');self.error=c('err');self.y=c('adjusted');self.s=c('sigma')
        self.z=c('zero');self.extra=c('extra')
        assert np.max(abs(self.y+self.z-self.raw))<1.e-8
        self.err=0.;self.test=0.;self.sub=0.;self.maxvel=0.;self.qmax=0.
        self.ll=self.score(np.zeros((1,1,3)))
    def shift(self,h,p,points=8):
        # Integrate line-of-sight velocity using the exact endpoint
        # difference of the Keplerian displacement over a uniform
        # exposure. Test it against direct velocity quadrature.
        x=h[:,0];e=h[:,1];q=h[:,2]
        def position(t):
            return ellipse(t,x,e,q)
        z=zproj(h)
        a=position(self.t+.5*self.width)
        b=position(self.t-.5*self.width)
        rate=(a-b)/self.width[None,:,None]
        v=4.74047*np.sum(rate*z[:,None],axis=2)/np.broadcast_to(p,(len(h),))[:,None]
        use=np.flatnonzero(np.isfinite(v[:,0]))
        if points:
            ix=np.unique(np.r_[use[:points],np.argsort(x)[:points],np.argsort((1.-e)**1.5*x)[:points]])
            a,b=leggauss(18)
            g=velocity(h[ix],np.broadcast_to(p,(len(h),))[ix],(self.t[:,None]+.5*self.width[:,None]*a).ravel())
            val=g.reshape(len(g),3,-1)@(.5*b)
            self.err=max(self.err,np.max(abs(val-v[ix])))
            assert self.err<.0005,self.err
        return v
    def score(self,L):
        result={}
        for name,y,s in [('plate',self.y,self.s),('catalog',self.raw,self.error),
          ('raw_floor',self.raw,self.s),('wide',self.y,np.hypot(self.error,.25))]:
            z=offset(y,s,L)
            result[name]=z-offset(y,s,np.zeros(3))
        # Check on the two independent differences with the common
        # first exposure subtracted in both coordinates.
        q=(L[:9]-self.y)
        d=q[...,1:]-q[...,0,None]
        C=np.diag(self.s[1:]**2)+self.s[0]**2
        pred=-.5*((d@np.linalg.inv(C))*d).sum(-1)
        a=self.y[1:]-self.y[0];pred+=.5*a@np.linalg.solve(C,a)
        self.test=max(self.test,np.max(abs(result['plate'][:9]-pred)))
        assert self.test<1.e-6,self.test
        return result
    def initial(self,h):
        self.long=-h.A.d['frac'][:,None]*self.shift(h.A.d['h'],h.plx)
        self.start=self.score(np.stack([self.long,-self.long],axis=1))
        self.wide=np.ptp(self.long,axis=1)
    def add(self,h,pass5):
        v=self.shift(h.last_apar,h.plx)
        v[~pass5]=0.
        self.maxvel=max(self.maxvel,float(abs(v).max()))
        u=self.long
        y=np.stack((u+v,-u-v,u-v,-u+v),axis=1)
        a=self.score(y)
        mid=velocity(h.last_apar,h.plx,self.t)
        mid[~pass5]=0.
        a['mid']=self.score(np.stack([u+mid,-u-mid,u-mid,-u+mid],axis=1))['plate']
        # A component-to-component comparison with slow drift removed
        # deliberately discards information on the long stellar binary.
        a['short_only']=self.score(np.stack([v,-v,-v,v],axis=1))['plate']
        init=dict(**self.start,mid=self.start['plate'],short_only=0.*self.start['plate'])
        cases={};rv=h.rv
        for key,z in a.items():
            cases[key]=(meanlog(rv.z+init[key]),meanlog(rv.v+z))
        cases['gaia']=(meanlog(rv.z),meanlog(rv.v))
        cases['no_rvs']=(meanlog(init['plate']),meanlog(a['plate']))
        # An incorrect independent choice of the two signs is only a
        # diagnostic. Combine the spectra before marginalizing instead.
        cases['detached']=(meanlog(rv.z)+meanlog(init['plate']),meanlog(rv.v)+meanlog(a['plate']))
        return cases,np.ptp(v,axis=1),np.ptp(y,axis=2)
def calculate(tag,kind,vis,law,match,rep,mode,number):
    base={'pub':'priorJoint','gl':'pixelJoint','w21':'pixelAlt','j1':'pixelAlt'}[kind]
    repeat=5 if kind=='pub'else 4
    if number>=0:repeat=number
    original=mode=='replay'
    oldtag=base if original else mode
    power=13;spill=.4
    h,lab=prepare(oldtag,'h23','common','rMass',rep,power,repeat,kind,vis,law,match,spill)
    N=h.N;seed=lab['base_seed']
    model=Map(vis,kind,spill);h.rv=Signed(h)
    ap=AP();ap.initial(h)
    x=qmc.Sobol(15,seed=seed).random_base2(power+repeat).reshape(-1,N,15)
    groups=defaultdict(list);counters=defaultdict(list)
    for j,point in enumerate(x):
        h.rng.shuffle(point)
        a,adj,proposal=model.sample(h,point,law,match)
        par,sky,basegt,newgt,ok,guard=h.solve(a,law,1,match)
        cases,span,total=ap.add(h,ok)
        for k,(r0,r1)in cases.items():
            groups[k+'_0'].append(r0);groups[k+'_1'].append(r1)
        # Independent Gaia RVS weights for the predicted infrared spans.
        g=sky['A']+adj
        v=h.rv.v
        for key,q in dict(gaia=g+meanlog(v),pass5=ok,adj=adj,wide=ap.wide,span=span,
                   pA=par['pA'],planet=par['planet'],pB=par['period'],moon=par['m'],
                   alpha=par['ampA'],delta=sky['A']-sky['null']).items():counters[key].append(q)
        for k,v0 in sky.items():counters['sky_'+k].append(v0)
        for k,v0 in dict(near1=total<=.1,near3=total<=.3,near10=total<=1.).items():
            counters[k].append((np.exp(v-logsumexp(v,axis=1)[:,None])*v0).sum(axis=1))
        if not j:print('pilot',lab,ap.err,ap.test,max(ap.wide),np.mean(ok),flush=True)
    d=records(counters);g=records(groups)
    keep=d['pass5'];w=d['adj'];area=logsumexp(w[keep]);norm=np.exp(w).mean()
    lab.update(tag=tag,bank=oldtag,source=base,method=mode)
    names=['null','A','B']+([]if match else ['both'])
    f='_'.join(['h23','common',kind,vis,law,str(int(match)),str(rep)])
    old={}
    if original:
        rows=rd(WIN/base/('result_'+f+'.csv'))
        old,=[r for r in rows if r['method']=='joint']
        assert int(old['base_seed'])==seed and abs(np.exp(area)-float(old['base_mass']))<1.e-5
    p=d['pA']
    bands={'all':keep,'short':keep&(p<3.),'outer':keep&(p>=100.)}
    for label,per in FOCUS.items():
        x=abs(1./p-1./per)*1900.
        for step in (.25,1.,3.):bands[label+str(step)]=keep&(x<step)
    main=[];parts=[];proof=0.
    for key in cases:
        scores={name:d['sky_'+name]+w+g[key+('_0' if name in ('null','B')else '_1')]for name in names}
        z={};h0=dict(**lab,case=key,base_mass=np.exp(area),accepted=np.sum(keep),norm=norm)
        for name,u in scores.items():
            vals=u[keep];tot=logsumexp(vals);r=np.exp(vals-tot)
            z[name]=tot;h0[name]=tot-area
            h0[name+'_ess']=1./(r@r);h0[name+'_peak']=max(r)
            m=u.reshape(len(u)//N,N);sel=keep.reshape(len(u)//N,N)
            pooled=logsumexp(np.where(sel,m,-np.inf),axis=0)
            t=np.exp(pooled-tot)
            h0[name+'_skyess']=1./(t@t);h0[name+'_skymax']=max(t)
            if original and key=='gaia':proof=max(proof,abs(h0[name]-float(old[name])))
        for label,m in bands.items():
            if not np.any(m):continue
            for name in ['A','both'] if not match else ['A']:
                u=scores[name][m];val=logsumexp(u);prob=np.exp(u-val)
                row=dict(**lab,case=key,region=label,which=name,n=len(u),prior_band=np.exp(logsumexp(w[m])-area),
                    fraction=np.exp(val-z[name]),log_mass=val-area,ess=1./(prob@prob),peak=max(prob))
                for k in ('pA','planet','alpha','span','wide','pB','moon'):
                    row[k]=prob@d[k][m]
                if key=='gaia':
                    for k in ('near1','near3','near10'):row[k]=prob@d[k][m]
                parts.append(row)
        main.append(h0)
    assert proof<1.e-5,proof
    audit=dict(**lab,volume=np.exp(area)/len(w),norm=norm,proof=proof,velocity=ap.err,offset=ap.test,
               largest=ap.maxvel,mirror=h.equal,axis=h.checkshort,sky=h.error,**h.rv.rv.diag())
    dest=WIN/tag;dest.mkdir(exist_ok=True,parents=True)
    for name,out in [('main',main),('band',parts),('audit',[audit])]:
        save(dest/(name+'_'+f+'.csv'),out,list(dict.fromkeys(k for r in out for k in r)))
    print('integrated',f,proof,ap.err,ap.test,norm,flush=True)
if __name__=='__main__':
    tag,methods,samples,law,mode,n=sys.argv[1:7]
    grid=list(product(methods.split(','),samples.split(','),map(int,[0,1])))
    rep,j=divmod(int(os.environ.get('SLURM_ARRAY_TASK_ID',0)),len(grid))
    kind,vis,match=grid[j]
    calculate(tag,kind,vis,law,match,rep,mode,int(n))

