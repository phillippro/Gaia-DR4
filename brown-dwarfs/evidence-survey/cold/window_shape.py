"""Search for constant off-axis light using only differential profile shape.

Project out position, intensity, sky level and slope in *each* CCD.
Allow arbitrary common AL shape corrections as functions of subpixel
offset, optionally by field or detector strip. Estimate a second image
from changes with sky projection, and repeat with even templates and
different nuisance models. Positions are conditional on the window centres
and masks. This is a conditional search for a contaminant, not a fit
of the companion's orbit or a precise reconstruction of the Gaia LSF.
"""
from window_scene_odds import *
def unpack(key,name):
    with np.load(WIN/'samples.npz')as z:
        a=z[key+'_samples']
        tid,j=z[key+'_index'].T
        pixel,width,u,v,t,row,fov,shear,day=z[key+'_config'].T
    pick=np.ones(len(a),bool)
    flags=set(name.split('_'))
    if 'omit'in flags:pick&=tid!=88752530242970139
    if 'calm'in flags:pick&=abs(shear)<1.
    if 'perp'in flags:pick&=(abs(-18405.*u+16913.*v)>4000.)
    if 'first'in flags:pick&=j<=4
    if 'last'in flags:pick&=j>=5
    if 'left'in flags:pick&=fov==1.
    if 'right'in flags:pick&=fov==2.
    if 'early'in flags:pick&=day<7.5*Y
    if 'late'in flags:pick&=day>=7.5*Y
    visits,ids=np.unique(tid,return_inverse=True)
    if 'half1'in flags:pick&=ids%2==0
    if 'half2'in flags:pick&=ids%2==1
    subs=lambda a:a[pick]
    q=SimpleNamespace()
    for f,x in [('samples',a),('j',j),('u',u),('v',v),('t',(t-7.5*Y)*(1.-vf.LB)),('row',row),('fov',fov),('width',width),('pixel',pixel)]:
        setattr(q,f,subs(x))
    q.visit,q.i=np.unique(tid[pick],return_inverse=True)
    assert not np.any(np.diff(q.i)<0)
    if not flags.intersection({'omit','calm','perp','first','last','left','right','early','late','half1','half2'}):
        assert np.all(pick)
    q.conf=name;q.key=key
    q.x=np.arange(12)[None,:]-q.pixel[:,None]
    bg0=np.median(q.samples[:,[0,1,10,11]],axis=1)
    lum=np.median(q.samples.sum(1)-12.*bg0)
    q.lum=lum
    assert lum>100.
    q.sig=np.sqrt(np.maximum(1.,bg0[:,None])+25.+lum*shape(q.x,.69,2.8)[0])
    return q
def proj(Z):
    u,d,v=np.linalg.svd(Z,full_matrices=False)
    return u[:,d>1.e-6*d[0]]
class Differential:
    def __init__(self,k,model):
        q=self.q=unpack(k,model)
        tilt='flat'not in model
        if 'default'in model:
            w=np.full((len(q.i),1),.65);b=w*0.+2.6
        else:w,b=calibrate(q,'free',tilt)
        self.w,self.b=w,b
        X=q.x;L,G=shape(X,w,b)
        B=bg(X,tilt);self.win=q.width[:,None]
        _,K,_=linear(q.samples,np.concatenate([B,L[:,:,None]],2),1./q.sig)
        med=np.array([np.median(K[q.j==c,-1])for c in q.j])
        assert min(med)>.3*q.lum and max(med)<2.*q.lum
        self.med=med
        A=[B,L[:,:,None],G[:,:,None]]
        if 'elastic'in model:
            dv=(shape(X,w+.001,b)[0]-shape(X,w-.001,b)[0])/.002
            A.append(dv[:,:,None])
        if 'curved'in model:A.append(X[:,:,None]**2)
        A=np.concatenate(A,axis=2)
        V=A/q.sig[:,:,None]
        Q=np.linalg.qr(V,mode='complete')[0][:,:,V.shape[2]:]
        err=max(abs((V.transpose((0,2,1))@Q)).ravel())
        assert err<1.e-7
        R=np.einsum('ij,ijk->ik',q.samples/q.sig,Q)
        # Controls with resolved structure may have very large scatter.
        # Report original Gaussian units. In a separate robustness test
        # give large residuals less weight as whole trials.
        nw=Q.shape[-1]
        if 'robust'in model:
            weight=np.minimum(1.,1.6/np.maximum(1.e-6,np.sqrt(np.mean(R*R,1))))
            Q*=weight[:,None,None]
            R*=weight[:,None]
        self.nw=nw
        self.Z=Q*(med[:,None]/q.sig)[:,:,None]
        self.id=np.repeat(q.i,nw)
        self.start=np.r_[0,np.flatnonzero(np.diff(self.id))+1]
        base=R.ravel()
        if 'bare' in model:
            M=np.empty((len(base),0))
        else:
            # A flexible, generally asymmetric mean response in AL
            # coordinates. No dependence on the putative sky position.
            RBF=np.exp(-.5*((X[:,:,None]-np.linspace(-6.,6.,19))/.53)**2)
            raw=(self.Z.transpose((0,2,1))@RBF).reshape((len(base),-1))
            C=[raw]
            if 'field'in model:
                C.append(raw*(np.repeat(q.fov,nw)-1.5)[:,None])
            if 'strip'in model:
                C+=[raw*(np.repeat(q.j,nw)==c)[:,None]for c in np.unique(q.j)[1:]]
            if 'visit'in model:
                C+=[raw*(np.repeat(q.row,nw)==c)[:,None]for c in np.unique(q.row)[1:]]
            M=proj(np.column_stack(C))
        self.N=np.ascontiguousarray(M)
        self.y=self.remove(base)
        test=np.max(abs(self.y@self.N),initial=0.)
        assert test<1.e-6
        self.scale=self.y@self.y/(len(self.y)-M.shape[1])
        self.rec=dict(key=k,model=model,n=len(q.visit),nccd=len(q.i),lights=q.lum,
             h=V.shape[2],nuisance=M.shape[1],dof=len(base)-M.shape[1],reduced=self.scale,
             base=base@base,chi=self.y@self.y,w=w.mean(),beta=b.mean(),check=max(err,test))
    def remove(self,v):
        return v-(v@self.N)@self.N.T
    def shifted(self,xy,even=False):
        q=self.q
        d=(xy[:,0,None]*q.u+xy[:,1,None]*q.v)/q.width
        V=shape(q.x[None,:,:]-d[:,:,None],self.w,self.b)[0]
        if even:V=.5*(V+shape(q.x[None,:,:]+d[:,:,None],self.w,self.b)[0])
        return np.einsum('bjk,jkm->bjm',V,self.Z).reshape(len(xy),-1)
    def template(self,xy,even=False):
        return self.remove(self.shifted(xy,even))
    def aggregate(self,V):
        return np.add.reduceat(V,self.start,axis=-1)
    def bank(self,xy,even=False):
        blocks=[];H=[]
        for i in range(0,len(xy),48):
            U=self.shifted(xy[i:i+48],even)
            f=self.remove(U)
            per=self.aggregate(f*self.y)
            blocks.append(per)
            H.append(np.sum(f*f,1))
        h=np.concatenate(H);s=np.vstack(blocks)
        assert np.min(h)>1.e-6
        return h,s
def grid(n,m):
    d=np.geomspace(36.,390.,n);a=(np.arange(m)+.5)*T/m
    x=np.repeat(d,m);a=np.tile(a,n)
    return x,a,np.column_stack([x*np.sin(a),x*np.cos(a)])
def peak(obj,d,a,xy,h,s,even,pw,tag):
    q=obj.q
    x=s.sum(1)
    chi=np.maximum(0.,x)**2/h
    # Self-normalized block scores for a conditional sign check. This
    # controls domination by a single visit. Neighboring visits on
    # the same day are grouped, and no fresh Gaia data are simulated.
    dd=q.t[np.r_[0,np.flatnonzero(np.diff(q.i))+1]]
    i0=np.r_[0,np.flatnonzero(np.diff(dd)>=1.)+1]
    score=np.add.reduceat(s,i0,axis=1)
    n=len(i0)
    denom=np.maximum(np.linalg.norm(score,axis=1),1.e-9)
    snr=x/denom
    N=min(2**n,2**pw)
    seed=vf.nums(f'shape_null_{q.key}_{q.conf}_{even}_{tag}')
    use=np.random.default_rng(seed)
    v=np.argmax(chi);u=np.argmax(snr)
    def sign(limit):
        out=[];hits=0;maxima=[]
        for j in range(0,N,768):
            end=min(N,j+768)
            if N==2**n:A=2*((np.arange(j,end)[:,None]>>np.arange(n))%2)-1.
            else:A=2.*use.integers(0,2,size=(end-j,n))-1.
            sim=(score/denom[:,None])@A.T
            maxima.append(np.max(sim,axis=0))
            hits+=sum(sim[v]>=snr[v]-1.e-7)
        M=np.concatenate(maxima)
        cr=int(N<2**n)
        return (sum(M>=limit-1.e-7)+cr)/(N+cr),np.quantile(M,.99),(hits+cr)/(N+cr)
    p,f99,pfix=sign(snr[u])
    details=[]
    for tag0,ind in [('weighted',v),('stable',u),('reference',np.argmin((xy[:,0]+114.)**2+(xy[:,1]+177.)**2))]:
        j=ind
        src=xy[j]
        profile=obj.shifted(src[None],even)[0]
        phase=T*q.t/PSTAR
        D=np.repeat(np.column_stack([np.ones_like(phase),np.cos(phase),np.sin(phase)]),obj.nw,axis=0)
        V=obj.remove((D*profile[:,None]).T)
        G=V@V.T;rhs=V@obj.y
        assert abs(G[0,0]/h[j]-1.)<1.e-8 and abs(rhs[0]-x[j])<1.e-6
        W=np.linalg.inv(G)
        F=W@rhs
        flux=x[j]/h[j];res=obj.y-V[0]*flux
        blocks=obj.aggregate(V[0]*res)
        se=np.linalg.norm(blocks)/h[j]
        m=dict(**obj.rec,even=int(even),trial=tag0,sep=d[j],PA=np.degrees(a[j])%(180. if even else 360.),
          E=src[0],N=src[1],chi_gain=chi[j],signal=snr[j],f=flux,ef=se,ef_white=1./np.sqrt(h[j]),
          maxshare=np.max(abs(score[j]))/denom[j],fit0=F[0],fitamp=np.linalg.norm(F[1:]),
          delta=F@rhs-x[j]**2/h[j],blocks=n,grid=len(x),seed=seed,nsim=N,
          pscan=p,critical=f99,pfix=pfix)
        details.append(m)
    return details
def run(tag,case,k,n,m,pw):
    t=monotonic()
    obj=Differential(k,case)
    d,a,xy=grid(n,m)
    out=[]
    for even in [False,True]:
        use=~(a>=T/2.)if even else np.ones(len(a),bool)
        z=xy[use]
        h,s=obj.bank(z,even)
        ss=peak(obj,d[use],a[use],z,h,s,even,pw,tag)
        out.extend(ss)
        print(k,case,even,len(h),[(round(t['sep']),round(t['PA']),round(t['signal'],2),round(t['pscan'],4))for t in ss],
             monotonic()-t,flush=True)
    dest=WIN/tag;dest.mkdir(exist_ok=True)
    vf.save(dest/f'shape_{k}_{case}.csv',out)
if __name__=='__main__':
    tag,cases,keys,n,m,pw=sys.argv[1:7]
    a=cases.split(',');b=keys.split(',')
    i,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    run(tag,a[j],b[i],int(n),int(m),int(pw))
