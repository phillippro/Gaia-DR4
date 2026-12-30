"""Coherent searches for short dips in the 16 usable TESS sectors.

The same grid, phase discretization, weights and sparse-cell rule apply
to the observed light curves, signed nulls and injected systems. The
phase bin nearest to the edges is not given fractional weight here.
Use exposure-integrated boxes on the ungrouped series for follow-up.
"""
from ffi_series import *
import ctypes as cc
ND=np.ctypeslib.ndpointer(dtype=np.float64,flags=('C_CONTIGUOUS',))
NI=np.ctypeslib.ndpointer(dtype=np.int32,flags=('C_CONTIGUOUS',))
def bank(t,step=1,grid='moon'):
    fmin=1./15.;fmax=1./.45
    u=fmin**(1./3.);v=fmax**(1./3.)
    # Equal spacing in f^(1/3) gives a uniform drift in units of
    # central transit duration for a circular test-particle orbit.
    f=np.linspace(u,v,int(np.ceil(3.*(v-u)*np.ptp(t)/.012*step))+1)**3
    bins=np.rint(96.*step*f**(-2./3.)).astype(np.int32)
    widths=np.array([2,3,4,6,9]if grid=='moon'else [4,6,9,13],np.int32)*int(step)
    return f,bins,widths.astype(np.int32)
def boxes(t,y,w,keep=1,step=1,grid='moon'):
    lib=cc.CDLL(str(P/'us_boxes.so'));fn=lib.uk_boxes;i=cc.c_int
    fn.argtypes=[i,i,ND,ND,ND,i,ND,NI,NI,i,i,ND];fn.restype=i
    v=np.asarray(y)
    if v.ndim==1:v=v[:,None]
    n,m=v.shape
    f,b,d=bank(t,step,grid)
    out=np.zeros((keep,m,5))
    assert np.isfinite(v).all()and n==len(t)
    n0=time.perf_counter()
    def a(z):return np.ascontiguousarray(z,dtype=np.float64)
    status=fn(n,m,a(t-t.min()),a(w),a(v),len(f),a(f),b,d,len(d),keep,out)
    cost=time.perf_counter()-n0
    assert status==0,status
    return out,f,b,cost
def windows(t,f,b,r):
    i=int(r[1]);j=int(r[2]);l=int(r[3]);p=1./f[i]
    epoch=t.min()+(j+.5*l)*p/b[i]
    dt=p*l/b[i]
    x=(t-epoch)/p;cycle=np.rint(x).astype(int)
    phase=(t-t.min())*f[i];nb=np.floor(b[i]*(phase-np.floor(phase))).astype(int)
    inside=(nb-j)%b[i]<l
    assert np.all((abs(abs(x-cycle)-.5*l/b[i])<1.e-8)|(inside==(abs(x-cycle)<.5*l/b[i])))
    return p,epoch,dt,cycle,inside
def assess(h,y,f,b,r):
    p,t0,d,z,u=windows(h.t,f,b,r)
    w=h.w
    N=w.sum();N0=w[u].sum()
    depth=(w@y/N-w[u]@y[u]/N0)/(1.-N0/N)
    score=depth*np.sqrt(N0*(1.-N0/N))
    assert abs(score-r[0])<1.e-6 and abs(depth-r[4])<1.e-6,(score,r)
    y0=w[~u]@y[~u]/w[~u].sum()
    def group(ix):
        a,g=np.unique(ix[u],return_inverse=True)
        M=np.bincount(g,w[u]);S=np.bincount(g,(y0-y[u])*w[u])
        peak=np.argmax(S)
        alt=(S.sum()-S[peak])/np.sqrt(max(1.e-5,M.sum()-M[peak]))
        return a,M,S,peak,alt
    a,M,S,i,power=group(z)
    c,V,H,j,lso=group(h.gid)
    odd=np.abs(a)%2==1
    q=dict(P=p,epoch=t0,duration=d,npts=int(u.sum()),ntrans=len(a),nloss=int((S>0.).sum()),score=score,
        support=M.sum(),depth=depth,dom=np.max(S)/sum(S),drop=power/h.sd,even=sum(S[~odd])/max(sum(M[~odd]),.01),
        odd=sum(S[odd])/max(sum(M[odd]),.01),error=abs(score-r[0]),nsec=len(c),npos=int(sum(H>0.)),
        top=h.blocks[c[j]].s,peak_sec=H[j]/sum(H),drop_sec=lso/h.sd,normal=score/h.sd,sd=h.sd,nh=len(y))
    events=[dict(sector=h.blocks[k].s,inside=sum(u&(h.gid==k)),support=v,depth=g/v,part=g/sum(H))for k,v,g in zip(c,V,H)]
    return q,events
def search(h,step,grid,tag):
    root=U/tag;root.mkdir(exist_ok=True)
    info=h.lab;kind='_'.join(info[k]for k in ('key','case','site','method','selection'))+'_'+str(step)
    out=[];sectors=[]
    R,f,b,dt=boxes(h.t,np.c_[h.y,-h.y],h.w,512,step,grid)
    for s in [1,-1]:
        v=R[:,int(s<0)];q=[]
        for r in v[np.argsort(-v[:,0])]:
            if r[0]<=0.:continue
            if any(abs(1./u['P']-f[int(r[1])])<.5*h.freq for u in q):continue
            a,p=assess(h,h.y*s,f,b,r)
            d=dict(tag=tag,**info,grid=grid,step=step,rank=len(q)+1,sign=s)
            q.append(a)
            out.append(dict(**d,**a,cpu=dt,bank=len(f)))
            if len(q)<=6:sectors.extend(dict(**d,P=a['P'],**j) for j in p)
            if len(q)==20:break
        print(tag,kind,s,round(dt,3),*[round(q[0][k],4)for k in ('P','normal','dom','drop','depth','peak_sec')],flush=True)
    save(root/f'peaks_{kind}.csv',out)
    save(root/f'sections_{kind}.csv',sectors)
    save(root/f'clean_{kind}.csv',[v.info for v in h.blocks])
def null(h,step,grid,tag,scheme,rep,num):
    root=U/tag;root.mkdir(exist_ok=True)
    lab=h.lab
    label='_'.join(map(str,[*lab.values(),grid,step,scheme,rep]))
    sd=seed(label)
    rng=np.random.default_rng(sd)
    y=h.y[:,None]*block_sign(h.t,num,rng,scheme)
    rows=[]
    for a in range(0,num,16):
        v=y[:,a:a+16]
        r,f,b,c=boxes(h.t,v,h.w,1,step,grid)
        for j,g in enumerate(r[0]):
            d,_=assess(h,v[:,j],f,b,g)
            rows.append(dict(tag=tag,**lab,grid=grid,step=step,scheme=scheme,rep=rep,draw=a+j,seed=sd,**d,bank=len(f),elapsed=c))
        print('null',label,len(rows),round(c,3),np.mean([g['normal']for g in rows]),flush=True)
    save(root/f'null_{label}.csv',rows)
def main():
    job,tag,keys,cases,sites,methods,sel,grid,step,branches=sys.argv[1:11]
    import itertools
    v=list(itertools.product(*[z.split(',')for z in (keys,cases,sites,methods,sel,grid,step,branches)]))
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    key,case,site,mode,select,grid,step,scheme=v[i%len(v)];rep=i//len(v)
    if site=='host':site={'w33':'H','w30':'T','w23':'M'}[key]
    h=series(key,case,site,mode,True,select)
    if job=='peak':search(h,int(step),grid,tag)
    elif job=='null':null(h,int(step),grid,tag,scheme,rep,int(sys.argv[11]))
    else:raise ValueError(job)
if __name__=='__main__':main()
