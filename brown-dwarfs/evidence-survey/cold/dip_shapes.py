"""Exposure-integrated shape of the photometric changes near J1316 B.

These fits condition on a period selected on the same archive images.
Do not interpret the fitted gains as detection probabilities or treat a
second cadence as an independent experiment. The artificial companion
is a dark circular disc, with zero *dynamical* mass in the sky path.
"""
from wide_test import *
from scipy.optimize import brentq
from scipy.special import logsumexp
W0=U/'shapes'
SEC={0:15,13:22,14:22,113:75,114:75,115:76,116:76}
P,E,WID=P14,E14,W14
def area(k,d):
    v=np.zeros_like(d)
    v[d<=1.-k]=k*k
    partial=(d<1.+k)&(d>1.-k);h=d[partial]
    x=(1.+h*h-k*k)/(2.*h);y=(k*k+h*h-1.)/(2.*k*h)
    v[partial]=(np.arccos(np.clip(x,-1.,1.))+k*k*np.arccos(np.clip(y,-1.,1.))-h*np.sqrt(np.maximum(1.-x*x,0.)))/np.pi
    return np.clip(v,0.,k*k)
def build(sec,kind,model,site,slope):
    tp=kind in ('TP','TPstellar')
    src='TP'if tp else 'FFI'
    if tp and sec==15:return []
    tce=trial()['tce']
    if not tp:
        a=inputs(sec);m=matrix(a,kind)
        j=a.labels.index((model,site))
        path=W/('areaPre'if sec in [15,22]else f'area{sec}')/f'stats_{sec}_{kind}.csv'
        summary=rd(path)
    else:
        a=read(sec,'TP','cut')
        lab='Bstellar' if kind=='TPstellar'else site
        j=a.labels.index(lab)
        ix=jobs().index((sec,'TP','box'))
        summary=rd(V/f'localFull/loss_{ix:02d}.csv')
    out=[]
    for n,c in events(sec,src,'box'):
        b,k=(.52,1)if slope=='line'else (.64,2)
        if not tp:
            h=probe(a,m,c,WID,0.,b,k,True)
            q=h[0];x=h[-2][:,j];dep=h[1][j]
            r,=[v for v in summary if v['model']==model and v['site']==site and v['name']=='box'and
                  int(v['cycle'])==n and v['baseline']==slope]
        else:
            q=extract(a,c,WID,0.,b,k)
            x=q.y[:,j];dep=q.loss[j]
            code='line'if slope=='line'else 'quadratic'
            r,=[v for v in summary if v['fit']==code and v['channel']==lab and int(v['cycle'])==n]
        raw=float(r['error'])
        scale=raw*np.sqrt(q.support)
        u=q.off/b;T=np.column_stack([u**i for i in range(k+1)])
        Q=np.linalg.qr(T,mode='reduced')[0]
        loss=-x+Q@(Q.T@x)
        y=loss/scale
        g=q.wave/scale;g-=Q@(Q.T@g)
        val=g@y/(g@g)
        test=max(abs(dep-float(r['loss'])),abs(dep-val),abs(raw-1./np.linalg.norm(g)))
        assert test<5.e-6,(test,sec,slope,kind,model,n)
        out.append(SimpleNamespace(s=sec,n=n,t=q.off,dt=q.dt,w=q.wave,ref=dep,sig=raw,
                        sigma=scale,Y=y,Q=Q,verify=test,complete=int(q.clean),overlap=abs(c-(tce[1]+3*tce[0]))<.25))
    return out
def mathgrid(mass,level):
    a=(1.2668653e8*mass*(P*86400./(2.*np.pi))**2)**(1./3.)/71492.
    # The projected position at t=0 is b. Let u be Eccentric Anomaly
    # minus pi. Then u+e sin u is the mean anomaly since apocentre.
    dt=(30. if level=='pilot'else 12.)/86400.
    ce=1. if level=='pilot'else .5 if level=='coarse'else .25
    g=np.arange(0.,.855+dt,dt)
    evalues=[0.,.50,.69,.84]if level=='pilot'else [0.,.20,.4,.5,.6,.65,.69,.73,.77,.81,.85,.90]
    bins=3 if level=='pilot'else 6 if level=='coarse'else 8
    for e in evalues:
        M=g*(2.*np.pi/P);u=M/(1.+e)
        for _ in range(6):u-=(u+e*np.sin(u)-M)/(1.+e*np.cos(u))
        assert max(abs(u+e*np.sin(u)-M))<1.e-10
        assert a*(1.-e)>3.
        h=a*np.sqrt(1.-e*e)*np.sin(u);v=(e+np.cos(u))/(1.+e)
        for k in (np.arange(1,6)*.08 if level=='pilot'else np.arange(1,21)*.025):
            for j in range(bins):
                beta=j/(bins-.5)
                b=beta*(1.+k)
                d=np.hypot(h,b*v)
                assert d[-1]>1.+k and min(np.diff(d))>=-1.e-10
                T1=np.interp(1.+k,d,g);T2=np.interp(1.-k,d,g,left=0.)
                loss=area(k,d)
                integ=np.r_[0.,np.cumsum(loss[:-1]+loss[1:])*.5*dt]
                assert abs(integ[-1]-integ[-3])<1.e-8
                x=dict(radius=k,b=b,beta=beta,e=e,axis=a,t14=48.*T1,t23=48.*T2,
                       ingress=24.*(T1-T2),maximum=loss[0],pericentre=a*(1.-e))
                yield x,g,integ
def shape(v,x,g,c):
    # Sort the interpolation queries once per template grid by
    # constructing a uniform cumulative grid, then index it directly.
    w=v.u
    z=c[w]+(c[w+1]-c[w])*v.fr
    y=((z[1]*v.sign[1]-z[0]*v.sign[0])/v.dt[None,:])/v.sigma
    assert min(y.ravel())> -1.e-7 and max(y.ravel())<x['maximum']/v.sigma+.00001
    a=y@v.Y;b=(y*y).sum(1)-((y@v.Q)**2).sum(1)
    assert min(b)>-1.e-6
    return a,np.maximum(0.,b)
def precompute(v,timing,dt):
    x=v.t[None,:]-timing[:,None]
    r=np.stack([x-v.dt[None,:]/2.,x+v.dt[None,:]/2.])
    v.sign=np.sign(r)
    q=abs(r)/dt
    v.u=np.floor(q).astype(np.int32);v.fr=q-v.u
def profile(v,theta,g,C,delta):
    # Largest numerical error from the primitive is tested separately
    # on a much denser reference. Exact encounter time varies through
    # the first and last shifts in proportion to the cycle count.
    a,b=shape(v,theta,g,C)
    i=np.searchsorted(delta,v.when,side='right')-1
    i=np.clip(i,0,len(delta)-2);f=(v.when-delta[i])/(delta[1]-delta[0])
    return a[i]*(1.-f)+a[i+1]*f,b[i]*(1.-f)+b[i+1]*f
def datasets(level):
    if level=='pilot':return [('joint','near','B','line',50.),('TP','native','B','line',50.)]
    if level=='fine':return [(m,p,j,'line',50.)for m,p,j in [('joint','near','B'),('joint','near','D'),('TP','native','B')]]
    return [(m,p,j,s,50.)for m,p,j in [('joint','near','B'),('joint','near','D'),('joint','both','B'),('outer','near','B'),
        ('stellar','near','B'),('joint','small','B'),('TP','native','B'),('TP','native','D'),('TPstellar','native','B')]for s in ['line','curved']]+[
        ('joint','near','B','line',m)for m in (13.,25.,80.)]
def run(tag,level,job):
    started=time.perf_counter()
    kind,model,site,slope,mass=datasets(level)[job]
    records=[q for s in (15,22,75,76)for q in build(s,kind,model,site,slope)]
    assert len(records)==(6 if kind.startswith('TP')else 7)
    root=W0/tag;root.mkdir(exist_ok=True,parents=True)
    lab=dict(tag=tag,job=job,source=kind,model=model,site=site,slope=slope,mass=mass)
    nshift={'pilot':7,'coarse':15,'fine':29}[level]
    # Offsets are conditional sensitivity checks. Half-width two hours
    # at either end. Keep the projected speed at the nominal period.
    shifts=np.linspace(-2.,2.,nshift)/24.
    lo,hi=[v.ravel()for v in np.meshgrid(shifts,shifts)]
    delta=np.linspace(-2.,2.,(nshift-1)*4+1)/24.
    one=[];mid=len(lo)//2
    assert lo[mid]==0. and hi[mid]==0.
    for v in records:
        v.when=lo+(hi-lo)*(v.n/116.)
        precompute(v,delta,(30. if level=='pilot'else 12.)/86400.)
        one.append(dict(**lab,cycle=v.n,sector=v.s,measurements=len(v.t),complete=v.complete,noise=v.sigma,
                        ref=v.ref,error=v.sig,transfer=v.verify))
    save(root/f'input_{job}.csv',one)
    cases={'all':[i for i,v in enumerate(records)if v.n!=114],
           'early':[i for i,v in enumerate(records)if v.s<70],
           'late':[i for i,v in enumerate(records)if v.s>=70 and v.n!=114],
           'no76':[i for i,v in enumerate(records)if v.s!=76 and v.n!=114],
           'no14':[i for i,v in enumerate(records)if v.n not in (14,114)],
           'partial':list(range(len(records)))}
    store=defaultdict(list);fit=[];ang=[];meta=[]
    # Keep the per-event sufficient statistics in memory during this fit.
    # Return each component of the fitted gain for cross-season tests.
    num=0
    for x,g,prim in mathgrid(mass,level):
        ab=np.array([profile(v,x,g,prim,delta)for v in records])
        if num==0:
            nr={'pilot':60,'coarse':1440,'fine':1920}[level]
            grid=np.empty((nr,len(records),2,len(lo)),dtype='f4')
        grid[num]=ab;meta.append(x);num+=1
    assert num==nr
    e=np.array([x['e']for x in meta]);circ=e==0.
    for name,index in cases.items():
        a,b=np.sum(grid[:,index],axis=1,dtype='f8').transpose(1,0,2)
        for light in ([12.,24.] if site=='B'else [24.]):
            power=2.*a*light-b*(light*light)
            for shape_name,ix in [('circle',circ),('apo',~circ),('fixed69',e==.69)]:
                for order in ['nominal','nearby']:
                    u=np.where(ix[:,None],power,-np.inf)
                    if order=='nominal':
                        j=np.argmax(u[:,mid]);i=mid
                    else:j,i=np.unravel_index(np.argmax(u),u.shape)
                    v=u[j,i]
                    row=dict(**lab,subset=name,shape=shape_name,clock=order,flux=light,cycles=len(index),
                             gain=v,first_h=24.*lo[i],last_h=24.*hi[i],period=P+(hi[i]-lo[i])/116.,**meta[j])
                    # Evaluate the chosen forecast on epochs outside the
                    # fitted subset using the same nuisance convention.
                    r=grid[j,:,:,i].astype('f8')
                    contribution=2.*r[:,0]*light-r[:,1]*light**2
                    assert abs(sum(contribution[index])-v)<1.e-4
                    row.update({'gain'+str(t.n):c for t,c in zip(records,contribution)})
                    row.update(early=sum(contribution[cases['early']]),late=sum(contribution[cases['late']]))
                    fit.append(row)
            if name=='all':
                for ecc in sorted(set(e)):
                    for order in ['nominal','nearby']:
                        idx=np.where(e==ecc)[0]
                        y=power[idx,:] if order=='nearby'else power[idx,mid:mid+1]
                        j,i=np.unravel_index(np.argmax(y),y.shape);j=idx[j];i=i if order=='nearby'else mid
                        ang.append(dict(**lab,flux=light,clock=order,first_h=24*lo[i],last_h=24*hi[i],gain=power[j,i],**meta[j]))
    for u,name in [(fit,'fit'),(ang,'grid')]:save(root/f'{name}_{job}.csv',u)
    print(tag,job,num,len(fit),len(ang),np.max(grid),time.perf_counter()-started)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(os.getenv('SLURM_ARRAY_TASK_ID',0)))

