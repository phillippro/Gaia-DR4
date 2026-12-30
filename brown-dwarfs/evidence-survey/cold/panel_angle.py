"""Control stars: can the fitted orientation imply a planetary mass?

Use the radial orbit of HIP 54597 to define *one* capped apparent size
range for all stars. No alternate star is assigned its own fitted radial
velocity. Keep e and the time of periastron fixed and average over the
argument of periastron at fixed node and inclination as a comparison to
the prediction using the published epochs of velocity. Because shifting
both node and argument by pi preserves the same projected orbit, only
one half circle of argument is required.
"""
from panel_fit import *
def cap(clock,rv,mass=13.,M=.75):
    w,axis,K=rv
    p=float(clock['P'])*(1.-vf.LB)
    m=mass/vf.J
    length=np.cbrt((M+m)*(p/Y)**2)*m/(m+M)
    s=axis/25.5/length
    assert 0.<s<1.
    return np.sqrt((1.-s)*(1.+s)),length*25.5
def plane(n,k,cm,axis):
    # More resolution near high masses where the axis is changing quickly.
    s,cw=np.polynomial.legendre.leggauss(n)
    x=np.r_[0.,.65,.91,.968,cm];w=.5*np.diff(x)
    r=(.5*(x[:-1]+x[1:])[:,None]+w[:,None]*s).ravel()
    p=(w[:,None]*cw).ravel()
    z=np.r_[-r[::-1],r]
    q=np.r_[p[::-1],p]/(2.*cm)
    cc=np.repeat(z,k);phi=np.tile(T*(np.arange(k)+.5)/k,len(z))
    amp=axis/np.sqrt(1.-cc**2)
    c=amp*np.cos(phi);s=amp*np.sin(phi)
    u=np.c_[c,-cc*s,s,cc*c]
    v=np.c_[-cc*s,-c,cc*c,-s]
    ww=np.log(np.repeat(q/k,k))
    assert abs(logsumexp(ww))<1.e-8
    return u,v,ww
def evaluate(g,rv,cm,nt,no,nw,jitter,floor):
    w,axis,K=rv
    u,v,lw=plane(nt,no,cm,axis)
    f=w+np.arange(nw)*np.pi/nw
    out=np.empty(nw);best=np.empty(nw)
    for j,theta in enumerate(f):
        co=u*np.cos(theta)+v*np.sin(theta)
        l=g.fixed(co,floor,jitter)
        out[j]=logsumexp(lw+l)
        best[j]=l.max()
    return out,best
def test(g,rv,cm,law,record):
    floor=.025
    prev=None;traces=[]
    for j,(nt,no,nw,steps)in enumerate([(8,48,10,80),(14,88,20,112),(20,128,40,144),(28,192,80,176),(40,256,120,208)]):
        vals,best=evaluate(g,rv,cm,nt,no,nw,steps,floor)
        zz=logsumexp(vals)-np.log(len(vals))
        score=np.r_[vals[0],zz]
        if j==0:
            first=score.copy()
            u,v,l=plane(nt,no,cm,rv[1])
            q=u*np.cos(rv[0])+v*np.sin(rv[0])
            qr=g.check(q[:4],floor,80)
            assert qr<2.e-7
        if prev is not None:
            change=max(abs(score-prev))
            if change<1.e-5 and (j>=2 or max(score)<2.):break
        prev=score
    r=dict(**record,capped=vals[0],averaged=zz,gain=score[0]-zz,better=sum(vals>vals[0]),phases=nw,delta=change,
           steps=j,qr=qr,best=best[0],initial=first[0],initial_gain=first[0]-first[1])
    traces=[dict(source_id=record['source_id'],hip=record['hip'],scenario=law,index=k,phases=nw,
                 degrees=k*180./nw,logZ=z,peak=best[k])for k,z in enumerate(vals)]
    return r,traces
def run(tag,n,idx,sample):
    clock=next(x for x in rd(N/'clocks.csv')if x['field']=='w14'and x['clock']=='main')
    rv=rv14(clock);cm,axis=cap(clock,rv)
    rows=[];trace=[];start=vf.time.monotonic()
    records=prepare_data(False)
    if sample!='all':
        trial=set(sample.split(','))
        records=[t for t in records if t[1]['hip']in trial]
        assert len(records)==len(trial)
    for i,(k,a,g,h)in enumerate(records):
        if i%n!=idx:continue
        for law in ['joint_loose','joint','gaia_loose']:
            obj,x=design(a,g,h,clock,law)
            rec=dict(source_id=k,hip=a['hip'],scenario=law,target=int(k==sid),cosmax=cm,axismax=axis,
                     K=rv[2],omega=rv[0],nG=x['nG'],nH=x['nH'])
            q,z=test(obj,rv,cm,law,rec)
            rows.append(q);trace+=z
            print(q['hip'],law,q['capped'],q['gain'],q['delta'],q['phases'],vf.time.monotonic()-start,flush=True)
    d=W/tag;d.mkdir(exist_ok=True,parents=True)
    if rows:
        save(d/f'score_{idx:02d}.csv',rows)
        save(d/f'angles_{idx:02d}.csv',trace)
if __name__=='__main__':
    args=sys.argv[1:];run(args[0],int(args[1]),int(os.getenv('SLURM_ARRAY_TASK_ID','0')),args[2])
