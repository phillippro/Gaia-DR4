"""Predict withheld Gaia intensities with images fitted in other visits.

The common selection does not depend on the single-source positions.
For each withheld CCD we integrate over its total flux on a common
normalization scale and project out a linear sky. Evaluate both the
predicted absolute position and a free translation of the entire pair.
With the latter score no absolute centre is required.
"""
from subpair import *
from scipy.special import logsumexp

def direct(a,p,ind):
    b=a.S[ind]@p[:a.n0];D=a.R[ind]@p[:a.n0]
    f,w0,beta=p[a.n0:a.n0+3]
    w=w0+a.shape[ind,1:]@p[a.n0+3:a.n0+2+a.shape.shape[1]]
    q=a.q
    pix=(b-q.ref[ind])/q.width[ind]
    dx=D/q.width[ind]
    z=p[a.tags.index('skew')]if 'skew'in a.tags else 0.
    c=p[-1]if 'colorpair'in a.tags else 0.
    def at(pos,delta,i):
        X=a.grid[None,:,:]-pos[:,:,None];Y=X-delta[:,:,None]
        width=w[i,None,None]
        def profile(k,s):
            value=(1.+(k/s)**2/(2.*beta))**(-beta)
            return value*(1.+z*np.tanh(.5*k))*np.exp(gammaln(beta)-gammaln(beta-.5))/(s*np.sqrt(2.*np.pi*beta))
        return (profile(X,width)+f*profile(Y,width+c))/(1.+f)
    return at,pix,dx,f
def score(a,p,ind,total):
    at,pos,d,f=direct(a,p,ind)
    q=a.q
    h=q.y[ind]
    # Use exactly the same weight and nuisance model for every
    # trial on held-out data. A broad data-based detector weight
    # is conditional. Use robust and Gaussian scores separately.
    noise=np.sqrt(25.+np.maximum(1.,h))
    B=a.bg[None,:,:]/noise[:,:,None]
    H=np.linalg.qr(B,mode='complete')[0][:,:,B.shape[2]:]/noise[:,:,None]
    y=np.einsum('ijk,ij->ik',H,h)
    v=np.sum(y*y,axis=1)
    m=len(ind)
    zp=np.zeros((m,4));zn=np.zeros_like(zp);err=0.
    def scores(i,x):
        A=np.einsum('ipj,ijk->ipk',x,H[i])
        q2=np.einsum('ijk,ijk->ij',A,A)
        xy=np.einsum('ijk,ik->ij',A,y[i])
        # Integrated amplitude in common total-count units. Check
        # against a very broad normal in the diffuse limit.
        def weight(sigma):
            den=q2+1./sigma**2
            r=np.maximum(0.,v[i,None]+(total/sigma)**2-(xy+total/sigma**2)**2/den)
            logdet=-.5*np.log(den*sigma**2)
            return logdet-.5*r,logdet-.5*(6.+H.shape[2])*np.log1p(r/6.)
        return np.stack([*weight(total*.25),*weight(total*1.e4)],axis=2)
    obj,_=a.scene(p)
    assert max(abs((at(pos[:,None],d[:,None],slice(None))[:,0,:]-obj[ind]/(1.+f)).ravel()))<1.e-8
    for j in range(0,m,32):
        i=slice(j,min(j+32,m))
        center=pos[i]+.5*d[i]
        z=at(pos[i,None],d[i,None],i)
        zp[i]=scores(i,z)[:,0]
        # Integrate over a common translation of the pair. Uniform
        # prior on any midpoint within the observed window, including
        # its half-sample edges. A second shifted grid tests convergence.
        size=h.shape[1]
        width=max(8,int(np.ceil(8.*np.sqrt(total/800.))))
        steps=max(64,width)*size*2
        grid=np.linspace(-.5,size-.5,steps,endpoint=False)+.5*size/steps
        x=at(grid[None,:]-.5*d[i,None],d[i,None],i)
        V=scores(i,x)
        zn[i]=logsumexp(V,axis=1)-np.log(len(grid))
        delta=logsumexp(V[:,::2],axis=1)-np.log(steps//2)-zn[i]
        err=max(err,np.max(np.abs(delta)))
    return zp,zn,err
def fit(path,k,name,fold):
    out=WIN/path;out.mkdir(exist_ok=True)
    model=name+'_trainonly'
    a=Blend(k,model+'_'+fold)
    p,err=a.solve()
    m=Blend(k,model+'_default')
    assert m.tags==a.tags,(m.tags,a.tags)
    xx=~np.isin(m.q.ids,a.q.ids)
    h=np.where(xx[m.q.i])[0]
    assert len(a.q.i)+len(h)==len(m.q.i) and len(h)
    b,n,qa=score(m,p,h,a.total)
    assert qa<.01,qa
    vec,f=a.extract(p)
    s=dict(key=k,model=name,fold=fold,train=a.q.n,test=sum(xx),nccd=len(h),nfree=len(p),
        grad=err,repeat=qa,ratio=f,sep=np.linalg.norm(vec[0]),pmE=vec[1,0],pmN=vec[1,1],beta=p[a.n0+2],
        width=p[a.n0+1],total=a.total,bound=sum((p-a.lo<1.e-5)|(a.hi-p<1.e-5)))
    rows=[]
    for j in np.flatnonzero(xx):
        use=m.q.i[h]==j
        r=dict(**s,tid=m.q.ids[j],t=m.q.t[h][use].mean(),n=sum(use))
        for l,z in [('abs',b),('shape',n)]:
            for col,v in zip(('gauss','robust','diffuse','heavy'),np.sum(z[use],axis=0)):
                r[l+'_'+col]=v
        rows.append(r)
    print(s,flush=True)
    save(out/f'cv_{k}_{name}_{fold}.csv',rows)
if __name__=='__main__':
    path,k,models,folds=sys.argv[1:5]
    a=models.split(',');b=folds.split(',')
    i,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(a))
    fit(path,k,a[j],b[i])

