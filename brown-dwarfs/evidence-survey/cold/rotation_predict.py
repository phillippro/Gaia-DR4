"""Does the stellar flux predict independent Gaia detector visits?

Refit rotational phase and amplitude and all orbital and image parameters
on the training visits. The scene basis, empirical calibration, trial
periods, selected CCDs and initial optimizer branch stay fixed. No held
visit is used for its own rotation prediction. Report the pixel loss per
visit, not an extra photometric likelihood.
"""
from variable_arc import *
from rotation_flux import fit as lightfit
from scipy.linalg import svdvals
def flux():
    h=rd(WIN/'rotation_index.csv')
    d={int(r['transit']):r for r in rd(P/'input/epoch_flux.csv')if r['key']=='w33'and r['body']=='A'}
    ids=np.array([int(r['tid'])for r in h])
    day=np.array([float(r['day'])for r in h])
    angle=np.array([float(r['ang'])for r in h])
    y=np.array([float(d[i]['g_flux'])for i in ids])
    e=np.array([float(d[i]['g_flux_error'])for i in ids])
    Z=np.column_stack([np.ones(len(h)),(day-np.mean(day))/1000.]+[f(k*angle)for k in (2.,4.,6.)for f in (np.sin,np.cos)])
    return ids,day,angle,y,e,Z
def train(data,keep,p):
    ids,t,h,y,e,X=data
    normal=np.median(y[keep])
    theta=(t-7.5*365.25)*2.*np.pi/p
    H=np.c_[np.sin(theta),np.cos(theta)]
    a,r,V=lightfit(np.c_[X,H],y/normal-1.,e/normal,keep)
    return H@a[-2:],np.linalg.norm(a[-2:])
def estimate(d,init,delta,float_lambda,lam,use):
    nvis=d.q.first
    d.a.delta=delta
    d.a.lam=lam
    m=d.a.m-2
    K=len(init)
    keep=use[d.q.i]
    # Last three residuals enforce a common physical domain.
    d.loss(init);extra=len(d.Y)-m*len(keep)
    assert extra==3,extra
    good=np.r_[np.repeat(keep,m),np.ones(extra,bool)]
    def fun(p):
        if float_lambda:d.a.lam=p[K]
        z=d.loss(p[:K])
        return z[good]
    def der(p):
        if float_lambda:
            if d.a.lam!=p[K]or not np.array_equal(d.p,p[:K]):fun(p)
            # dP/dlambda equals the logit flux derivative at fixed
            # component positions times delta/[r(1-r)]. This holds
            # for the projected and robustified pixel derivatives too.
            f=np.r_[np.repeat(delta/(d.r*(1.-d.r)),m),np.zeros(extra)]
            return np.c_[d.J,d.J[:,8+d.index]*f][good]
        return d.jac(p)[good]
    start=np.r_[init,lam] if float_lambda else init.copy()
    b=(np.r_[d.lt,-.25],np.r_[d.gt,1.75])if float_lambda else (d.lt,d.gt)
    err=0.
    if float_lambda:
        u=start.copy();v=start.copy()
        u[-1]+=2.e-5;v[-1]-=2.e-5
        diff=(fun(u)-fun(v))/4.e-5
        err=max(abs(der(start)[:,-1]-diff))
        assert err<1.e-5,err
    f=least_squares(fun,start,der,x_scale='jac',bounds=b,max_nfev=180,ftol=4.e-10,xtol=1.e-10,gtol=1.e-6)
    fun(f.x)
    verify=abs(2.*f.cost-sum(d.L[keep])-d.penalty)
    assert verify<1.e-6,verify
    J=der(f.x)
    val=svdvals(J/np.maximum(1.e-12,np.linalg.norm(J,axis=0)))
    loss=np.add.reduceat(d.L,nvis)
    return f.x[:K].copy(),loss,dict(verify=verify,jac=err,loss=2.*f.cost,penalty=d.penalty,
        lam=d.a.lam,flux=d.r,test=sum(loss[~use]),train=sum(loss[use]),steps=f.nfev,status=f.status,
        rank=sum(val>1.e-8),pars=len(f.x),singular=val[-1],maxgrad=f.optimality,
        mass=d.mass,period=d.orbit[0],alpha=f.x[6],bad=sum(d.amp<=0.))
def run_one(tag,code,scheme,index):
    arc,_=empirical(code,'none',0.)
    d=Detector(code,arc=arc)
    name=('vrPilot'if code=='a1'else 'vrCal')
    with np.load(WIN/name/f'variable_{code}_none_0.npz')as z:
        p=z['p'];d.loss(p)
        assert max(abs(d.L-z['score']))<1.e-4 and np.array_equal(d.q.tid,z['ids'])
    data=flux();ids,t,angle,*_=data
    i=np.searchsorted(ids,d.q.ids)
    assert np.all(ids[i]==d.q.ids)
    order=np.argsort(t[i]);group=np.cumsum(np.diff(t[i][order],prepend=t[i].min()-10.)>3.)-1
    bucket=group[order.argsort()]
    if scheme=='sequence':fold=bucket%5
    elif scheme=='season':fold=bucket*5//(group.max()+1)
    elif scheme=='angle':fold=np.floor((angle[i]/np.pi%1.)*20.).astype(int)%5
    else:raise ValueError(scheme)
    if index<0:keep=np.ones(len(t),bool)
    else:keep=np.min(abs(t[:,None]-t[i][fold==index]),axis=1)>3.
    use=keep[i]
    # For angle splits, the buffer visits are neither fitted nor scored.
    test=fold==index
    assert not np.any(use&test)
    hold=i[test]
    conditions=[('rot',1.03011357534044),('aperture',1.0302603352086/(1.-1.550519768e-8)),('fast',.26681877991595/(1.-1.550519768e-8))]
    curves={k:train(data,keep,b)for k,b in conditions}
    curves['null']=(np.zeros(len(t)),0.)
    visits=[];fits=[]
    label=dict(tag=tag,code=code,scheme=scheme,fold=index,nflux=sum(keep),ntrain=sum(use),ntest=sum(test),buffer=sum(~(test|use)))
    root=WIN/tag;root.mkdir(exist_ok=True)
    for mode,target in [('null',0),('rot',1),('rot',0),('rot',2),('aperture',1),('aperture',2),('fast',1)]:
        wave,amp=curves[mode]
        trial='constant' if mode=='null'else mode+('_both' if target==2 else '_A'+str(target+1))
        x,L,m=estimate(d,p,wave[i][d.q.i],target==2,float(target!=0),use)
        if mode=='null':p=x;L0=L
        m.update(test=sum(L[test]),gain=sum(L0[test]-L[test]),change=sum(L0[use]-L[use]),
                 modulation=amp,ypred=np.std(wave[hold])if len(hold)else 0.)
        meta=dict(**label,trial=trial)
        fits.append(dict(**meta,**m))
        for j in np.flatnonzero(test):
            visits.append(dict(**meta,tid=ids[i[j]],t=t[i[j]],group=bucket[j],angle=angle[i[j]],delta=wave[i[j]],
                               loss=L[j],baseline=L0[j],gain=L0[j]-L[j]))
        print(code,scheme,index,trial,*[round(m[k],5)for k in ('loss','gain','lam','mass','status','penalty','singular')],flush=True)
    stem=f'{code}_{scheme}_{index}.csv'
    save(root/('train_'+stem),fits)
    if visits:save(root/('visits_'+stem),visits)
if __name__=='__main__':
    tag,codes,schemes,folds=sys.argv[1:5]
    run_one(tag,*list(product(codes.split(','),schemes.split(','),map(int,folds.split(','))))[int(os.getenv('SLURM_ARRAY_TASK_ID',0))])
