"""Positive additions to the original data in the field of HD 206893 c.

All target locations are specified from a forecast made with these dates
removed. Add a projected complex point source to each individual DIT of
the original data. Do not subtract either an alias or the putative c.
The amplitude here is in normalized coherent units, not sky contrast.
"""
from modes import *
from raw_null import vector
import copy
from pathlib import Path
cases=[('c206','59454c'),('206c','60127c'),('c206','60462c'),('c206','60465c'),('j206','60491c'),('c206','60834c')]
def additions(s,x):
    # Whitening and leakage projection are linear at fixed errors.
    # Only the numerator is changed by the new source. Reuse both
    # denominator harmonics with their original interpolants.
    f=copy.copy(s);f.r=[]
    for r in s.r:
        v=copy.copy(r)
        v.y=vector(r,x)*1.e-4
        v.curve=copy.copy(r.curve);v.curve.c=r.curve.c.copy()
        c,d,g,h=v.H;n=len(v.w)
        w=(c-1j*d)*v.y[:n]+(g-1j*h)*v.y[n:]
        w*=v.L
        t=r.curve.x
        z=t[:,None];delta=-1j*(v.nu-1.)
        if r.factored:
            a=np.expm1(z*delta)@w
            u=np.divide(a,t,where=t!=0.,out=np.full_like(a,delta@w))
        else:u=np.exp(z*delta)@w
        v.curve.c[:,:,0]=CubicSpline(t,u,extrapolate=False).c
        f.r.append(v)
    f.refresh()
    return f

class MultiMap:
    def __init__(self,s,f,scales):
        self.s=s;self.f=f;self.a=scales
        self.origin=s.origin;self.radius=s.radius
        self.repeat=False
    def totals(self,points):
        a,b=self.s.totals(points);c,_=self.f.totals(points)
        if self.repeat:q=np.repeat(self.a,a.shape[-1]//len(self.a));return a+q*c,b
        return a[None]+c[None]*self.a[:,None,None],b
def solve(m,amp,v,g,N):
    # Independent maxima for every injection. The locations used to
    # generate the artificial sources are not used to initialize a fit.
    h=2*m.radius/N
    u=(np.arange(N)+.5)*h-m.radius
    xy=np.stack(np.meshgrid(u,u),axis=-1).reshape(-1,2)+m.origin
    raw=np.empty((len(m.a),N*N))
    for i in range(0,len(xy),768):
        n,b=m.totals(xy[i:i+768])
        assert b.min()>=0. and np.isfinite(n).all()
        raw[:,i:i+768]=logbf(n.swapaxes(0,1),b[:,None,:],amp,v)
    raw=raw.reshape(len(m.a),N,N)
    start=np.stack([best(xy,r,22) for r in raw])
    assert start.shape==(len(m.a),22,2)
    m.repeat=True
    pos,z,C,ok=refine(m,start.reshape(-1,2),amp,v,14)
    m.repeat=False
    pos=pos.reshape(len(m.a),22,2);z=z.reshape(len(m.a),22)
    ok=ok.reshape(z.shape)
    # Include the observed grid maxima in case the gradient is poorly
    # conditioned. Re-evaluate at the final points and their neighbours.
    p,q=m.totals(start.reshape(-1,2))
    p=p.reshape(len(m.a),p.shape[1],len(m.a),22)
    q=q.reshape(q.shape[0],len(m.a),22)
    b=np.stack([logbf(p[i,:,i,:],q[:,i,:],amp,v) for i in range(len(m.a))])
    z0=z.copy()
    swap=(~np.isfinite(z))|(b>z)
    pos[swap]=start[swap];z[swap]=b[swap];ok[swap]=False
    assert np.max(abs(b.max(1)-raw.max((1,2))))<.0001
    out=[]
    n,b=m.totals(g[None]);base=logbf(n.swapaxes(0,1),b[:,None,:],amp,v).ravel()
    for i,row in enumerate(z):
        j=row.argmax();pt=pos[i,j]
        sel=norm(pos[i]-pt,axis=1)>1.
        gap=row[j]-max(row[sel],default=np.nan)
        out.append(dict(east=pt[0],north=pt[1],error=norm(pt-g),peak=row[j],
               grid_max=raw[i].max(),pred=base[i],loss=row[j]-base[i],gap=gap,
               refined=int(ok[i,j]),near=int(norm(pt-g)<.5),
               margin=m.radius-abs(pt-m.origin).max()))
    return out
def execute(seq,grid):
    start=time.time()
    offset,k=divmod(seq,len(cases))
    hd,night=cases[k]
    r,=[r for r in read(ROOT.parent/'results/c_prior.csv') if r['model']=='0' and int(float(r['mjd']))==int(night[:5])]
    x0=np.array([float(r['regE50']),float(r['regN50'])])
    angle=(offset-1)*TAU/8.
    delta=(0. if offset==0 else 4.)*np.array([np.cos(angle),np.sin(angle)])
    x=x0+delta
    info=read(OUT/('tile_%s_%s_main.csv'%(hd,night)))[0]
    amp,v=map(float,(info['scale'],info['variance']))
    label,s=model(hd,night,0)
    assert (abs(x-s.origin)<s.radius-1.5).all()
    print(hd,night,s.origin,s.radius,len(s.r),len(s.labels),x0,x,label,s.kernel,time.time()-start,flush=True)
    f=additions(s,x)
    a,b=s.totals(x[None]);c,_=f.totals(x[None])
    err=max(abs(c[:,0]/b[:,0]*1.e4-1.))
    assert err<.0001,err
    test=np.r_[x[None],s.origin[None],np.atleast_2d([float(info['xpeak']),float(info['ypeak'])])]
    e1=[];e2=[]
    for p in test:
        d=np.array([z.direct(p) for z in f.r])
        t=f.combine(d);e1.append(abs(t-f.get(p)))
        N,B=(s.W@d).T
        z=logbf(N,B,amp,v);u=logbf(*f.totals(p[None]),amp,v)[0]
        e2.append(abs(z-u))
    print('projected check',err,e1,e2,time.time()-start,flush=True)
    assert max(e2)<.20
    # Probe the range of received amplitudes on the bright earlier dates,
    # plus deliberately strong positive controls and reversed phase tests.
    levels=np.array([-100.,-50.,0.,25.,50.,75.,100.,150.,225.,350.,500.,750.,1000.])
    m=MultiMap(s,f,levels/100.)
    n=2*int(np.ceil(s.radius/grid))
    mode=solve(m,amp,v,x,n)
    common=dict(seq=seq,night=night,hd=hd,offset=offset,control=int(k==0),mesh=grid,actual_step=2*s.radius/n,
                width=amp,var=v,x0=x0[0],y0=x0[1],x=x[0],y=x[1],distance_fiber=norm(x-np.mean(
                [archive(hd,int(z['ix']))['location'] for z in associations(hd,night) if z['role']=='off_axis'],axis=0)),
                noise=(v/b.sum())**.5*1.e6,signed=a.sum()/b.sum()*1.e6,spread=np.std(a/b*1.e6),
                check=err,discrepancy=max(e2),elapsed=time.time()-start)
    data=[dict(common,ppm=level,**w) for level,w in zip(levels,mode)]
    for a in data:print(a['ppm'],a['error'],a['peak'],a['loss'],a['gap'],a['near'],flush=True)
    print(common,flush=True)
    save('cadd_%03d_%d'%(seq,round(grid*1000)),data)
if __name__=='__main__':
    execute(int(os.environ['SLURM_ARRAY_TASK_ID']),float(sys.argv[1]))
