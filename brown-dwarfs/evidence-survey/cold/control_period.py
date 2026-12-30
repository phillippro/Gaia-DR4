"""A comparison field selected without using astrometric periods.

Blind searches share frequency grid and masks with the standalone
companion search. Construct a local atmospheric/attitude proxy from
other stars in the same FoV. Never include the target in that proxy.
The reference panel tests shared errors, not exchangeability of all
astrophysical or source-specific signals in the field.
"""
from window_test import *
from scipy.stats import chi2
def sample(folder):
    sid=systems['w27']['b_id']
    d,drop=epochs('w27','core')
    db=defaultdict(list)
    for r in vf.rd(WIN/folder/'control_dates.csv'):db[r['source_id']].append(r)
    stars={sid:d}
    for row in vf.rd(WIN/'comparison.csv'):
        x=row['source_id'];z=db[x]
        if len(z)>=20:
            stars[x]=sorted(z,key=lambda r:float(r['t']))
    return sid,stars
def meta(scans,i):
    t,u,v,y,s,J,j,l,Z,X=geometry(scans,'core',0)
    f=np.array([(int(r['transit_id'])>>15)&3 for r in scans])
    det=np.array([(int(r['transit_id'])>>12)&7 for r in scans])
    leverage=np.sum(X**2,0)
    noise=np.hypot(s,j)
    w=1./noise
    b=np.linalg.lstsq(J*w[:,None],y*w,rcond=None)[0]
    # PRESS residuals estimate the systematic per transit with the
    # source-specific astrometric model fitted on all other visits.
    resid=(y-J@b)/np.maximum(leverage,.001)
    sigma=noise/np.sqrt(np.maximum(leverage,.001))
    assert max(abs(resid*leverage*w-X.T@(Z@y)))<1.e-6
    return np.c_[t,u,v,resid,sigma,f,det,np.full(len(y),i)]
def adjust(raw,all_data,row=False):
    out=[]
    for t,u,v,r,s,f,a,i in raw:
        m=(all_data[:,7]!=i)&(all_data[:,5]==f)&(abs(all_data[:,0]-t)<240./86400.)
        if row:m&=all_data[:,6]==a
        m&=(u*all_data[:,1]+v*all_data[:,2]>.995)
        z=all_data[m]
        assert len(set(z[:,7]))==len(z)
        x,dx=z[:,3:5].T
        low=3 if row else 6
        if len(z)<low:
            out.append([len(z),0.,0.,0.,0.]);continue
        w=1./dx**2
        med=np.median(x)
        delta=np.clip(x-med,-3.*dx,3.*dx)
        val=med+w@delta/w.sum()
        sigma=np.sqrt(max(1.,w@((x-val)**2)/(len(x)-1.))/w.sum())
        out.append([len(z),val,sigma,med,(w@w)/w.sum()**2])
    return np.array(out)
def matched(scans,q,kind):
    if kind=='unadjusted':return scans
    data=[]
    for r,(_,x,e,med,_) in zip(scans,q):
        new=dict(r)
        new['y']=float(r['y'])-(med if kind=='median'else x)
        if kind!='fixed':new['scaled']=np.hypot(float(r['scaled']),e)
        data.append(new)
    return data
def field_test(stars):
    scores=[];info=[];times=[];index=[];starscore=[];starinfo=[]
    for j,(k,d) in enumerate(stars.items()):
        t,u,v,y,s,J,z,l,W,X=geometry(d,'core',0)
        A=W@terms(t,u,v,PSTAR)
        pts=(X.T@A)*(X.T@(W@y))[:,None]
        scores.extend(pts);info.append(A.T@A);times.extend(t)
        index.extend([j]*len(d))
        starscore.append(pts.sum(0))
        starinfo.append(A.T@A)
    V=np.sum(info,0)
    F=np.linalg.inv(V)
    U=np.sum(scores,0)
    b=F@U
    assert np.max(abs(U-np.sum(starscore,0)))<1.e-6
    idx=np.argsort(times);g=groups(np.array(times)[idx],1.)
    result=[]
    for k,q,h in [('source',np.array(starscore),len(starscore)),('day',np.array(scores)[idx],max(g)+1)]:
        score=q
        if k=='day':
            score=np.zeros((h,4))
            np.add.at(score,g,q)
        stat=U@b
        rg=np.random.default_rng(vf.nums('common_day_W27_'+k))
        total=65536;num=0
        for l in range(0,total,1024):
            z=(2*rg.integers(0,2,size=(1024,h))-1)@score
            num+=sum(((z@F)*z).sum(1)>=stat-1.e-9)
        G=np.linalg.inv(V)
        C=(G@score.T)@(score@G)*(h/(h-1.))
        result.append(dict(unit=k,n=len(stars),visits=len(times),groups=h,axis=spectral(b),
          cosE=b[0],sinE=b[1],cosN=b[2],sinN=b[3],chi=stat,p=chi2.sf(stat,4),
          wild=(num+1.)/(1.+total),draws=total,e_max=np.sqrt(np.max(np.linalg.eigvalsh(C)))))
    return result
def calibrate(scans,sid,kind,extra,nsim):
    t,u,v,y,s,J,_=readout(scans,'core',0)
    if extra is not None:J=shrink(J,extra)
    j=jitter(J,y,s)
    _,W,X=projector(J,y,s,j)
    D=terms(t,u,v,PSTAR)
    Q=W@D;r=W@y;L=r@r;df=len(r)
    e=np.linalg.norm(orth(Q).T@r)**2
    B=np.linalg.lstsq(Q,r,rcond=None)[0]
    w=quads(J,y,s,D,128)
    def prob(x):
        return ftest.sf(.25*(df-4.)*x/max(1.e-10,L-x),4,df-4)
    F=freqset();M,chi=trial(t,u,v,W,y,F)
    opt,idx=optimize(t,u,v,W,y,F,chi,10.,300.)
    gp=opt['grid_peak']
    q=dict(source_id=sid,version=kind,n=len(scans),rank=df,groups=int(groups(t,1.).max()+1),
          sigma=np.median(s),jitter=j,noise=L/df,span=np.ptp(t),axis=spectral(B),
          cosE=B[0],sinE=B[1],cosN=B[2],sinN=B[3],fixed=e,fixed_F=prob(e),fixed_unit=e*df/L,
          logZ025=w['025'],logZ100=w['100'],peak=opt['peak'],peak_F=prob(opt['peak']),
          peak_unit=opt['peak']*df/L,period=opt['period'],near=int(abs(1./opt['period']-1./PSTAR)<1./np.ptp(t)),
          peak_axis=opt['axis'],grid=gp,sims=nsim)
    if nsim:
        seed=vf.nums('local_field_27_'+sid)
        rg=np.random.default_rng(seed)
        blocks=groups(t,1.)
        raw=(r@X)/np.sqrt(np.maximum(1.e-10,np.sum(X**2,0)))
        s=rg.choice([-1.,1.],size=(nsim,max(blocks)+1))
        H=(s[:,blocks]*raw)@X.T
        for tag,z in [('unit',rg.normal(size=(nsim,df))),('wild',H)]:
            den=np.sum(z*z,1)
            g=maxima(M,z,[idx])[0]
            fixed=np.sum((z@orth(Q))**2,1)
            q[tag]=(1.+np.sum(g*L>=gp*den-1.e-6))/(nsim+1.)
            q[tag+'_fixed']=(1.+np.sum(fixed*L>=e*den-1.e-6))/(nsim+1.)
        q['seed']=seed
    return q
def execute(folder,out,power,step,index):
    early=monotonic()
    sid,stars=sample(folder)
    controls={k:d for k,d in stars.items()if k!=sid}
    dest=WIN/out;dest.mkdir(exist_ok=True)
    obs={k:meta(v,j) for j,(k,v) in enumerate(stars.items())}
    ref=np.concatenate([obs[k]for k in controls])
    if index==0:vf.save(dest/'coherent.csv',field_test(controls))
    rows=[]
    for j,(k,d) in enumerate(stars.items()):
        if j%step!=index:continue
        a=adjust(obs[k],ref)
        good=a[:,2]>0.
        q=['unadjusted','local']
        if k==sid:
            q+=['fixed','median','row','fit_proxy']
            b=adjust(obs[k],ref,True)
            vf.save(dest/'proxy.csv',[dict(transit_id=y['transit_id'],day=y['day'],resid=z[3],err=z[4],
                 matched=x[0],centre=x[1],error=x[2],median=x[3],inv_ess=x[4],same_row=r[0],row_centre=r[1],row_err=r[2])
                 for y,x,r,z in zip(d,a,b,obs[k])])
        for name in q:
            proxy=b if name=='row' else a;extra=None
            if name=='fit_proxy':
                extra=proxy[:,1:2]
                data=d
            else:data=matched(d,proxy,name)
            n=(1<<power)if (name in ('unadjusted','local')or k==sid)else 0
            r=calibrate(data,k,name,extra,n)
            ok=proxy[:,2]>0.
            r.update(medians=np.median(proxy[:,0]),covered=sum(ok),rms=np.std(proxy[ok,1]) if sum(ok)else 0.,
              proxy_err=np.median(proxy[ok,2])if sum(ok)else 0.)
            rows.append(r)
            print(k,name,r['fixed'],r['period'],r.get('wild'),monotonic()-early,flush=True)
    if rows:vf.save(dest/('period_%02d.csv'%index),rows)
if __name__=='__main__':
    folder,dest,power,step=sys.argv[1:5]
    execute(folder,dest,int(power),int(step),int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
