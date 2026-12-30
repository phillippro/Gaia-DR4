"""Day/night sampling, out-of-sample prediction and optical amplitude priors.

Compare a free sinusoid with a Gaussian prior on both quadratures.
Evaluate the surrogate maxima on identical grids. Marginalization
retains all frequencies, including almost singular daily aliases.
The scan conditions on the estimated weights and clipping. No absolute
probability of a satellite follows from these photometric statistics.
"""
from ground_seasons import *
from scipy.special import logsumexp
from scipy.optimize import minimize_scalar
from itertools import product
CYCLES={'w23A':1.2607844881820414,'w23B':.2027654,'w30A':.34653693616030057,
        'w30C':.2028480,'w33A':1.03027755,'w33B':.545861608711826}
BANDS={'w23A':'zr','w23B':'zi','w30A':'zr','w30C':'zr','w33A':'zr','w33B':'zi'}
PRIOR=[.005,.02,.08]
def menu():
    return [(s,m,h)for s in CYCLES for m,h in [('field','all'),('field',BANDS[s]),('matched','all'),('moon','all')]]
def grid(p):
    H=p.h11;J=p.h22;K=p.h12
    weak=.5*((H+J)-np.hypot(H-J,2.*K))
    assert min(weak)>0.
    # Inverse and Occam factor for each width, before seeing the period.
    sets=[]
    for scale in PRIOR:
        a=1./scale**2
        D=p.det+(H+J)*a+a*a
        sets.append(((J+a)/D,-2.*K/D,(H+a)/D,np.log(D/a**2)))
    return weak/(.5*np.sum(p.w)),sets
def scores(v,x,y):
    xx=x*x;yy=y*y;xy=x*y
    s=[]
    for a,b,c,d in v:
        s.append(.5*(a*xx+b*xy+c*yy-d))
    return np.logaddexp(np.logaddexp(*s[:2]),s[2])-np.log(3.)
def exact(h,b):
    L=[];beta=[]
    for scale in PRIOR:
        Z=h+np.eye(2)/scale**2
        u=np.linalg.solve(Z,b)
        L.append(.5*(u@b-np.linalg.slogdet(Z*scale**2)[1]))
        beta.append(u)
    ell=logsumexp(L)
    return ell-np.log(len(L)),np.exp(L-ell)@np.stack(beta)
def outsample(g,star,mode):
    p=Ground(stack(star,g,mode))
    sens,v=grid(p)
    b=p.transform(p.sw*p.r)
    ell=scores(v,b.real,b.imag)
    width=1./np.ptp(p.t);df=p.f[1]-p.f[0]
    d=p.f-1./CYCLES[star]
    local=abs(d)<=1.5*width
    q=np.where(local)[0]
    timing=abs(p.f-1.)<1.5*width
    j0=np.argmax(p.pow);j1=np.argmax(ell)
    logmass=logsumexp(ell)
    check=[]
    for j in (0,j0,j1,q[0],len(p.f)-1):
        y,x,H,Z=p.explicit(p.f[j],smear=False)
        a,_=exact(H,Z.T@p.r);check.append(abs(a-ell[j]))
    assert max(check)<1.e-5
    # Use the grid maximum as the statistic in all randomizations.
    # Refine off-grid just for the coefficient prediction.
    selected=[]
    for name,stat,permit in [('free',p.pow,np.arange(len(d))),('marginal',ell,np.arange(len(d))),
                       ('coverage',p.pow,np.nonzero(sens>=.2)[0]),('near',ell,q)]:
        j=permit[np.argmax(stat[permit])]
        def score(f):
            y,x,H,Z=p.explicit(f)
            return y if name in ('free','coverage')else exact(H,Z.T@p.r)[0]
        fit=minimize_scalar(lambda u:-score(p.f[j]+u),method='bounded',bounds=(-df,df),options=dict(xatol=1.e-11))
        f=p.f[j]+fit.x
        tr=direct(g,f);u,x=exact(tr.H,tr.B)
        z=x if name in ('near','marginal')else tr.b
        assert abs((-fit.fun)-(u if name in ('near','marginal')else tr.meta['power']))<1.e-5
        r=dict(rule=name,period=1./f,grid=stat[j],optimum=-fit.fun,marginal=u,span=np.ptp(p.t),
               power=tr.meta['power'],sensitivity=sens[j],grid_period=1./p.f[j],grid_size=len(d),
               near=abs(f-1./CYCLES[star])/width,theta=np.arctan2(z[1],z[0])/TWO,amp=np.linalg.norm(z),
               ndata=len(p.t),unshrunk=np.linalg.norm(tr.b),regular=np.linalg.norm(x),at_day=abs(f-1.)/width)
        selected.append((r,z,f))
    return SimpleNamespace(p=p,v=v,ell=ell,pow=p.pow,sens=sens,q=q,day=timing,selected=selected,check=max(check))
def train(tag,num):
    star,mode,band=menu()[num];label=dict(star=star,mode=mode,band=band)
    g=[x for x in sample(star,mode)if x.s==band or band=='all'];assert g
    t=np.concatenate([x.t for x in g])
    years=np.maximum(0,np.floor((t-1240.)/365.25)).astype(int)
    splits=[('all',np.zeros(len(t),bool))]+[(str(i),years==i)for i in np.unique(years)]
    result=[];records=[]
    for key,ix in splits:
        if key=='all':tr=g
        else:
            start=0;tr=[];te=[]
            for a in g:
                split=ix[start:start+len(a.t)];start+=len(a.t)
                if sum(split)>=12:
                    b=make(a,split,sum(split)<65)
                    if b is not None:te.append(b)
                if sum(~split)>50:
                    b=make(a,~split,False)
                    if b is not None:tr.append(b)
            if not te or not tr:continue
        u=outsample(tr,star,mode)
        mass=logsumexp(u.ell)
        lab=dict(**label,part=key,index=num,ref=CYCLES[star],log_avg=mass-np.log(len(u.ell)),
           fraction=np.exp(logsumexp(u.ell[u.q])-mass),day=np.exp(logsumexp(u.ell[u.day])-mass),
           low=np.exp(logsumexp(u.ell[u.sens<.2])-mass),grid_check=u.check,fft=u.p.prec,metric=u.p.mat)
        for report,z,f in u.selected:
            extra={}
            if key!='all':
                w=direct(te,f)
                extra=dict(nte=w.meta['n'],gain=z@(2.*w.B-w.H@z),amp_test=w.meta['amp'],err_test=w.meta['err'],
                           offset=phase(w.meta['phase']-report['theta']),phase_err=w.meta['phase_err'])
            result.append(dict(**lab,**report,**extra))
        if key=='all':
            for t0 in (1.,1.00273790935,1./CYCLES[star],5.-2./29.52999461904342):
                jj=abs(u.p.f-t0)<=1.5/np.ptp(u.p.t)
                j=np.argmax(np.where(jj,u.pow,-np.inf))
                r=direct(tr,u.p.f[j])
                records.append(dict(**lab,trial=1./t0,best=1./u.p.f[j],power=u.pow[j],score=u.ell[j],
                         conditional=np.exp(logsumexp(u.ell[jj])-mass),sensitivity=u.sens[j],amp=r.meta['amp'],
                         err=r.meta['err'],condition=r.meta['rank']))
    root=U/tag;root.mkdir(exist_ok=True)
    save(root/f'seasons_{num}.csv',result,list(dict.fromkeys(k for r in result for k in r)))
    save(root/f'alias_{num}.csv',records)
    print(label,len(result),result[0]['period'],result[1]['period'],result[1]['log_avg'],result[1]['fraction'])
def calibrate(tag,ix,draw,rep):
    star,mode,band=menu()[ix]
    g=[x for x in sample(star,mode)if band=='all'or x.s==band]
    u=outsample(g,star,mode);p=u.p
    raw=len(p.f);sel=u.sens>=.2
    invsort=np.argsort(p.t)
    def measure(y,s):
        return np.array([maxval(y),maxval(s),maxval(y[sel]),logsumexp(s)-np.log(raw),maxval(s[u.q]),maxval(y[u.q])])
    maxval=np.max
    obs=measure(p.pow,u.ell)
    result=[]
    for width in [1.,7.]:
        sd=seed(str([tag,ix,rep,width,'ztr']))
        y=block_sign(p.t[invsort],draw,np.random.default_rng(sd),str(width))[np.argsort(invsort)]
        vals=[]
        for w in y.T:
            b=p.transform(p.sw*p.project(p.r*w))
            x=b.real;z=b.imag
            y0=(x*x*p.h22-2.*x*z*p.h12+z*z*p.h11)/p.det
            s=scores(u.v,x,z)
            vals.append(measure(y0,s))
        t=np.stack(vals)
        for j,lab in enumerate(['free','marginal','coverage','average','near','nearFree']):
            scan=t[:,[0,1][lab=='near']]if j>=4 else t[:,j]
            result.append(dict(star=star,mode=mode,band=band,index=ix,days=width,rep=rep,seed=sd,rule=lab,
               draws=draw,obs=obs[j],median=np.median(t[:,j]),p95=np.percentile(t[:,j],95),
               ge=sum(t[:,j]>=obs[j]),high=sum(scan>=obs[j]),fft=p.prec,check=u.check))
    root=U/tag;root.mkdir(exist_ok=True)
    save(root/f'null_{ix}_{rep}.csv',result)
    print(star,mode,band,draw,result[1]['ge'],result[-2]['high'],flush=True)
if __name__=='__main__':
    action,tag=sys.argv[1:3]
    num=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    if action=='train':train(tag,num)
    else:
        use=list(map(int,sys.argv[3].split(',')))
        rep,j=divmod(num,len(use))
        calibrate(tag,use[j],int(sys.argv[4]),rep)
