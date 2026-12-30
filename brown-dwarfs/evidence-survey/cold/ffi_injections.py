"""Recovery of geometrically transiting moons under the measured noise.

Draw inclinations conditional on transit. Apply finite exposures, dilute
the light by a possible second emitter and refit trends in real data.
Compare the strongest trial in the whole search against calibrated
maxima. No orientation prior or nontransiting limit is implicit.
"""
from ffi_boxes import *
from scipy.stats import qmc
from itertools import product
# TESS flux units from the scene and the catalogue T ratios. 50 MJ,
# 1 RJ is a reference, not the true mass or radius of each component.
BFLUX={'w23':4.,'w30':2.,'w33':24.}
def blocked(r,d):
    # Area of overlap of two discs in units of the primary-disc area.
    r=float(r);d=np.maximum(d,0.);f=np.zeros_like(d)
    f[d<=abs(1.-r)]=min(1.,r)**2
    ok=(d>abs(1.-r))&(d<1.+r)
    h=d[ok]
    a=np.clip((h*h+1.-r*r)/(2.*h),-1.,1.)
    b=np.clip((h*h+r*r-1.)/(2.*h*r),-1.,1.)
    f[ok]=(np.arccos(a)+r*r*np.arccos(b)-h*np.sqrt(1.-a*a))/np.pi
    return np.clip(f,0.,1.)
def transit(t,dt,P,epoch,b,r,m,steps=21):
    # Jupiter equatorial nominal radius and gravitational parameter.
    a=(1.2668653e8*m*(P*86400./TWO)**2)**(1./3.)/71492.
    assert a>1.+r and 0.<=b<1.+r
    inc=b/a
    arg=np.sqrt(((1.+r)**2-b*b)/(a*a-b*b))
    duration=P/np.pi*np.arcsin(arg)
    phase=(t-epoch)/P
    state=P*(phase-np.rint(phase))
    use=abs(state)<.5*(duration+dt)
    off=(np.arange(steps)+.5)/steps-.5
    theta=TWO/P*(state[use,None]+dt[use,None]*off)
    sep=np.sqrt(b*b+(a*a-b*b)*np.sin(theta)**2)
    result=np.zeros(len(t));result[use]=np.mean(blocked(r,sep),axis=1)
    good=result>0.
    visits=len(set(np.rint(phase[good]).astype(int)))
    return result,dict(separation=a,duration=duration,prob=(1.+r)/a,inc=np.rad2deg(np.arccos(inc)),
        ntrue=int(sum(good)),events=visits,max_drop=max(result),exp_minutes=1440.*result@dt)
def placed(h,vector):
    # The detector model is linear after fixing the median scene.
    # A negative signal in B alters only its channel in the nominal
    # extraction. On injection, redo the nuisance fit at native bins.
    output=[]
    for j,d in enumerate(h.blocks):
        y=d.raw+vector[h.gid==j]
        m,x,s=robust(d.X,y,d.sig)
        v=x-d.S@np.clip(x,-4.*s,4.*s)
        # Use the pre-injection scale and weights for the detection
        # statistic, so the null cut has the same units at every depth.
        u=np.clip(v,-d.clip*d.z,d.clip*d.z)
        output.append(u-np.average(u,weights=d.w))
    return np.concatenate(output)
def combine(h,vals,period,epoch,duration,shadow,f,b,row):
    r,_=assess(h,vals,f,b,row)
    p,t0,dt,c,u=windows(h.t,f,b,row)
    # Dimensionless match of the true exposure curve with the detected
    # in-transit indicator, after allowing a constant background.
    def corr(x,y):
        x=x-np.average(x,weights=h.w);y=y-np.average(y,weights=h.w)
        n=np.sqrt((h.w@x**2)*(h.w@y**2))
        return (h.w*x)@y/n if n else 0.
    delta=(p-period)/period
    drift=np.ptp(h.t)*abs(delta)
    # Accept a frequency error no larger than one eclipse over the
    # full campaign. Also require temporal overlap. No harmonic credit.
    same=drift<duration
    match=corr(shadow,u.astype(float))
    ratio=p/period
    alias=next((z for z in [.25,1./3.,.5,2./3.,1.,1.5,2.,3.,4.]if np.ptp(h.t)*abs(ratio/z-1.)<max(duration,dt)),0.)
    return dict(fitP=p,fitEpoch=t0,fitDur=dt,power=r['normal'],fitDepth=r['depth'],fitEvents=r['ntrans'],fitSect=r['nsec'],
                share=r['peak_sec'],largest=r['dom'],drift=drift,overlap=match,period_ok=int(same),alias=alias,
                recovered=int(same and match>=.45))
def menu(kind):
    if kind=='pilot':
        return [('w33',1.,.2,50.),('w33',.5,.45,50.),('w23',1.,.7,50.),('w30',1.,.95,50.)]
    if kind=='reference':return [('w33',a,r,50.)for a in (1.,.5)for r in (.1,.15,.2,.3,.45,.60)]
    if kind=='weak':return [(s,1.,r,50.)for s in ('w23','w30')for r in (.35,.65,.95)]
    if kind=='mass':return [('w33',a,r,m) for a in (.5,1.) for r in (.2,.3)for m in (30.,80.)]
    raise KeyError(kind)
def run(tag,kind,n,job):
    items=menu(kind)
    rep,i=divmod(job,len(items))
    key,lum,radius,mass=items[i]
    start=time.perf_counter()
    h=series(key)
    root=U/tag;root.mkdir(exist_ok=True)
    base=placed(h,np.zeros(len(h.t)))
    first=np.max(abs(base-h.y))
    assert first<1.e-8,first
    sd=seed('moon_'+key+'_'+str(rep))
    assert n&(n-1)==0
    sample=qmc.Sobol(d=3,scramble=True,seed=sd).random_base2(int(np.log2(n)))
    res=[];inject=[];shadow=[]
    scale=BFLUX[key]*lum
    for j,(x,y,z)in enumerate(sample):
        per=.45*(15./.45)**x
        time0=h.t.min()+per*y
        b=z*(1.+radius)
        curve,info=transit(h.t,h.dt,per,time0,b,radius,mass)
        precise,_=transit(h.t,h.dt,per,time0,b,radius,mass,89)
        err=max(abs(precise-curve))
        assert err<.0065,err
        q=placed(h,-scale*curve)
        shadow.append(curve);inject.append(q)
        gain=np.sqrt((h.w@(curve*curve)))*scale/h.sd
        pred=np.sqrt(h.w@((q-base)**2))/h.sd
        res.append(dict(tag=tag,kind=kind,key=key,job=job,rep=rep,draw=j,seed=sd,component=lum,flux=scale,
            radius=radius,mass=mass,period=per,epoch=time0,b=b,phase=y,formal=gain,processed=pred,retained=pred/gain if gain else '',
            check=first,quad=err,**info))
    v=np.column_stack(inject)
    peaks,f,b,cost=boxes(h.t,v,h.w)
    for j,a in enumerate(res):
        u=combine(h,v[:,j],a['period'],a['epoch'],a['duration'],shadow[j],f,b,peaks[0,j])
        a.update(**u,grid=len(f),seconds=cost)
    save(root/f'recovery_{kind}_{job}.csv',res)
    print(key,kind,rep,lum,radius,mass,sum(r['recovered']for r in res),max(r['quad']for r in res),cost,time.perf_counter()-start,flush=True)
if __name__=='__main__':
    run(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
