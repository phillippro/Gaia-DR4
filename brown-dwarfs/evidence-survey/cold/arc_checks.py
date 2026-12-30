"""Tests of the J1316 near-quarter-year residual in detector coordinates.

Compare the two possible hosts, joint, common and purely differential
motion, and additional angular and annual pointing terms. Predict omitted
groups in the local score, retaining their full nuisance projection.
These are stability tests after finding a peak. The linearization point
and robust weights use all visits, so a split is not independent evidence.
"""
from arc_limit import *
def get_fit(code):
    if code in ('a1','b1'):return baseline(code)
    d=Detector(code,'common')
    with np.load(WIN/'dirQuiet'/f'solution_{code}_base_0.6_1.npz')as h:
        p=h['p'];d.loss(p)
        assert max(abs(h['score']-d.L))<1.e-5
    return d,p
def nuisance(r,case):
    # Every column below is a common AL translation of the two sources.
    h=r.H;m=r.m;n=r.n
    if case=='joint':return h
    if case=='shape':
        d=r.a
        # Free AL centre on every CCD, before summing by transit.
        # The barycentre, mass fraction and pointing prior drop out.
        z=r.Z.copy()
        x=d.db
        z-=x[:,:,None]*(np.einsum('ij,ijk->ik',x,z)/np.sum(x*x,axis=1)[:,None])[:,None,:]
        assert max(abs(z[:,:,1+6]).ravel())<1.e-8
        z[:,:,1+6]=0.
        z[:,:,1+8:1+8+d.index]=0.
        z[:,:,-3]=0.
        a=r.all((z.transpose(0,2,1)@z)*r.weight[:,None,None])
        g=G(a,3)
        assert np.max(abs(g[:,:,m+1:].sum(2)))<1.e-6
        return g
    y=h[:,:,m+1:].sum(2)
    s=y[:,m+1:].sum(1)
    assert np.all(s>0.)
    if case=='relative':
        g=h-y[:,:,None]*y[:,None,:]/s[:,None,None]
        assert abs(g[:,:,m+1:].sum(2)).max()<1.e-6
        return g
    if case=='scan':
        ang=np.arctan2(r.U[:,0],r.U[:,1])
        f=np.arange(2,6)[:,None]*ang[None]
        Z=np.vstack([np.sin(f),np.cos(f)]).T
    elif case.startswith('year'):
        # A vector systematic on the tangent plane of one source
        # repeated at annual harmonics 1,...,k in the common centre.
        Z=np.concatenate(harmonic(r.t,r.U,np.arange(1,int(case[-1])+1)/Y),axis=1)
    elif case=='attitude':
        # Arbitrary common displacement in each 10-day group.
        g=np.unique(np.floor(r.t/10.),return_inverse=True)[1]
        Z=np.eye(g.max()+1)[g]
    else:raise ValueError(case)
    g=Z.shape[1]
    B=np.zeros((n,h.shape[1]+g,h.shape[1]))
    B[:,:m+1,:m+1]=np.eye(m+1)
    B[:,m+1:m+1+g,m+1:]=Z[:,:,None]
    B[:,-2:,-2:]=np.eye(2)
    return (B@h)@B.transpose(0,2,1)
class Subset:
    def __init__(self,r,case,keep=None):
        if keep is None:keep=np.ones(r.n,bool)
        H=self.allH=nuisance(r,case)
        self.r=r;self.keep=keep
        self.t=r.t[keep];self.U=r.U[keep]
        self.n=len(self.t);self.a=r.a
        self.case=case;self.H=h=H[keep]
        b=self.meta=h.shape[1]-2
        self.m=b-1
        A=h[:,1:b,1:b].sum(0)
        inv,self.rank=precision(A,tol=1.e-10)
        self.inv=inv
        self.cal=-inv@h[:,1:b,0].sum(0)
        self.beta=h[:,1:b,0]+h[:,1:b,1:b]@self.cal
        self.b=[]
        for label,v in enumerate(([1.,0.],[0.,1.],[1.,1.])):
            Z=h[:,-2:,:].transpose(0,2,1)@np.array(v)
            V=Z[:,1:b]
            g=Z[:,0]+V@self.cal
            D=Z[:,-2:]@v
            K=np.diag(D)-V@inv@V.T
            self.b.append((g,.5*(K+K.T),V,D))
    def compare(self,k,f,x):
        # Expected loss on the held-out data after fitting the two
        # nuisance solutions on the training part only.
        r=self.r;H=self.allH
        t=harmonic(r.t,r.U,f)[0]@x
        use=self.keep
        g,K,V,D=self.b[k];c=self.cal
        z=c-self.inv@V.T@t[use]
        a=np.r_[1.,c,0.,0.]
        b=np.broadcast_to(np.r_[1.,z,0.,0.],(len(t),len(a))).copy()
        b[:,-2:]=t[:,None]*np.array(([1.,0.],[0.,1.],[1.,1.])[k])[None]
        delta=np.einsum('i,nij,j->n',a,H,a)-np.einsum('ni,nij,nj->n',b,H,b)
        e=-2.*(t[use]@g)-t[use]@K@t[use]
        assert abs(sum(delta[use])-e)<2.e-5
        zero=np.einsum('i,nij,j->n',a,H,a)
        # Compare predicted and observed perturbation scales when a
        # local Taylor expansion extrapolates beyond the training set.
        null=H[:,0,0]
        drift=a.copy();drift[0]=0.
        drift2=b.copy();drift2[:,0]=0.
        shift=np.maximum(np.einsum('i,nij,j->n',drift,H,drift),np.einsum('ni,nij,nj->n',drift2,H,drift2))
        return delta,z,zero,null,shift
def freqs(y,mass,limit,step=7):
    # Keep the same physical period support even in tests with time gaps.
    a=y.r
    d=y.a
    N=int(np.ptp(a.t)*(2.-1./300.)*step)+1
    f=np.linspace(1./300.,2.,N)
    s=(mass/J/(f*Y)**2)**(1./3.)
    per=(d.mass/J*d.orbit[0]**2)**(1./3.)*(1.-d.orbit[1])
    ok=per/s>=5.
    return f[ok],s[ok]*d.arc.plx*limit/mass
def select(y,k,mass,limit,step,full):
    f,cap=freqs(y,mass,limit,step)
    if not full:
        ok=(1./f>73.)&(1./f<115.)
        f=f[ok];cap=cap[ok]
    f0=np.array([1./90.27,4./Y])
    cap0=(mass/J/(f0*Y)**2)**(1./3.)*y.a.arc.plx*limit/mass
    f=np.r_[f,f0];cap=np.r_[cap,cap0]
    g=y.b[k][0]
    H,M=basis(y,k,f)
    b=-M@g
    free=np.linalg.solve(H,b[:,:,None])[:,:,0]
    p=np.sum(b*free,1)
    h=upper(b,p,np.linalg.eigvalsh(H)[:,0],cap)
    j=np.argmax(h[:-2])
    v,*_=capped(H[j:j+1],b[j:j+1],cap[j:j+1])
    subset=h>=v[0]-1.e-6
    subset[-2:]=True
    i=np.flatnonzero(subset)
    val,x,gap,it=capped(H[i],b[i],cap[i])
    assert max(gap)<1.1e-6
    where=i[np.argmax(val[:-2])]
    out=[]
    for kind,j in [('search',where),('reference',len(f)-2),('annual4',len(f)-1)]:
        q=np.searchsorted(i,j)
        delta,z,zero,raw,shift=y.compare(k,f[j],x[q])
        assert abs(sum(delta[y.keep])-val[q])<2.e-5
        assert val[q]<=p[j]+2.e-5
        tr=delta[y.keep];te=delta[~y.keep]
        s=np.linalg.svd(x[q].reshape(2,2),compute_uv=False)
        major=np.linalg.svd(free[j].reshape(2,2),compute_uv=False)[0]
        r=dict(mode=kind,ntrain=y.n,dim=y.m,rank=y.rank,P=1./f[j],power=val[q],unconstrained=p[j],cap=cap[j],
           axis=s[0],minor=s[1],mass=limit*s[0]/cap[j],free_mass=limit*major/cap[j],
           ntest=len(te),test=sum(te),wins=sum(te>0.),
           null_test=sum(zero[~y.keep]),null_initial=sum(raw[~y.keep]),
           shift_train=max(shift[y.keep]),shift_test=max(shift[~y.keep],default=0.),
           extrapolation=int(np.any(shift[~y.keep]>raw[~y.keep])),worst=min(te,default=''),best=max(te,default=''),
           trainwins=sum(tr>0.),maxgain=max(tr),mingain=min(tr),best_day=y.t[np.argmax(tr)],
           min_day=y.t[np.argmin(tr)],**{'x'+str(z):u for z,u in enumerate(x[q])})
        out.append((r,delta))
    return out
def folds(r,plan):
    masks={'all':np.ones(r.n,bool)}
    if plan=='base':return masks
    omit=[]
    if plan in ('cv','broad'):
        for span in (3.,30.,60.):
            v=np.unique(np.floor(r.t/span),return_inverse=True)[1]
            for i in range(4):masks['day%d_%d'%(span,i)]=(v%4!=i)
        parts=np.linspace(min(r.t),max(r.t)+1.e-7,5)
        for j in range(4):masks[f'season{j}']=(r.t<parts[j])|(r.t>=parts[j+1])
        for j,part in enumerate((r.t<0.,r.t>=0.)):masks['half'+str(j)]=part
    elif plan=='influence':
        for span in (3.,30.):
            v=np.unique(np.floor(r.t/span),return_inverse=True)[1]
            for i in np.unique(v):masks['omit%d_%d'%(span,i)]=v!=i
    elif plan!='base':raise ValueError(plan)
    return masks
def main():
    tag,codes,models,cases,sides,plan,step=sys.argv[1:8]
    sets=list(product(codes.split(','),models.split(','),cases.split(','),map(int,sides.split(','))))
    code,model,case,side=sets[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    d,p=get_fit(code);r=Residual(d,model);k=side-1
    mass=(d.mass*(p[6]if k!=0 else 1.-p[6]))if code[0]=='a'else 65.
    limit=13.
    path=WIN/tag;path.mkdir(exist_ok=True)
    out=[];vis=[]
    for name,keep in folds(r,plan).items():
        y=Subset(r,case,keep)
        full=name=='all'or plan=='broad'
        lab=dict(tag=tag,code=code,model=model,case=case,side=side,host=mass,limit=limit,plan=plan,fold=name,broad=int(full))
        for row,delta in select(y,k,mass,limit,int(step),full):
            out.append(dict(**lab,**row))
            if name=='all':
                for i,power in enumerate(delta):
                    vis.append(dict(**lab,mode=row['mode'],tid=d.q.ids[i],time=r.t[i],fov=int(d.q.fov[d.q.first[i]]),
                                angle=np.rad2deg(np.arctan2(*r.U[i])),gain=power))
        print(code,model,case,k,name,y.rank,y.m,*[round(z,6)for z in (out[-3]['P'],out[-3]['power'],out[-3]['test'],out[-2]['test'])],flush=True)
    stem=f'{code}_{model}_{case}_{side}.csv'
    save(path/('stability_'+stem),out);save(path/('visits_'+stem),vis)
if __name__=='__main__':main()
