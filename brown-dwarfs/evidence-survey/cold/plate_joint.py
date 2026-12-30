"""Forward model of optical positions of both A and B.

All positions are conditional on the same sky and image orbits as
the Gaia likelihood. Plates shared by A and B have a nonzero
cross-covariance estimated from the field-star calibration. A PS1
image of an unresolved pair measures a light centre with a passband
response. The barycentre and the Gaia light centre need not coincide.
"""
from plates_data import plate,frame,F,rd,P,SimpleNamespace,np,block_diag
from plate_likelihood import PlateCompanion,coordinates,predict,logsumexp
from plate_binary import Marginal,agree,peak
def primary(key,p,mode='paired'):
    raw=sorted([r for r in rd(F/'joint/corrected.csv')if r['key']==key],key=lambda r:float(r['mjd']))
    assert len(raw)==dict(w23=16,w30=58,w33=42)[key]
    n=len(raw);b=p.n
    tr=lambda k:np.array([r[k]for r in raw])
    col=lambda k:tr(k).astype(float)
    q=next(t for t in rd(P/'targets.csv')if t['key']==key)
    a0={r['id']:frame(r['ra0'],r['dec0'])for r in rd(F/'centres.csv')}
    A=a0[q['a_id']];B=a0[q['b_id']]
    assert set(tr('id'))=={q['a_id']}
    ref=B if key=='w33'else A
    W=ref[:2]@B[:2].T
    V=ref[:2]@A[:2].T
    pos=np.c_[col('east0'),col('north0')]
    ra,dec=np.deg2rad([col('ra'),col('dec')])
    x=np.c_[np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)]@A.T
    chk=np.max(abs(x[:,:2]/x[:,2,None]*(180.*3600000./np.pi)-np.c_[col('de'),col('dn')]-pos))
    assert chk<1.e-5,chk
    t=col('t')/365.25
    pf=np.c_[col('pfE'),col('pfN')]
    X=np.zeros((2*n,6));X[::2,0]=X[1::2,1]=1.;X[::2,2]=X[1::2,3]=t;X[:,5]=pf.ravel()
    noise=col('noise')**2
    blocks=[np.array([[u,h],[h,v]])for u,h,v in zip(col('var_e')+noise,col('cov'),col('var_n')+noise)]
    scale,night,width,field,zen=(1.17,6.,8.,12.,8.)
    if mode=='formal':scale,night,width,field,zen=(1.,0.,0.,0.,0.)
    if mode=='wide':scale,night,width,field,zen=(1.6,12.,15.,20.,15.)
    nightid=np.floor(col('mjd'))
    ids,groups=np.unique(tr('band'),return_inverse=True)
    U=np.eye(len(ids))[groups.ravel()]
    v=np.c_[col('ze'),col('zn')]@(A[:2]@B[:2].T).T
    H=(U[:,None,:]*v[:,:,None]).reshape(2*n,-1)
    C=block_diag(*blocks)*scale**2+np.kron((nightid[:,None]==nightid)*night**2+(U@U.T)*width**2+field**2,np.eye(2))+(H@H.T)*zen**2
    off=np.zeros((2*n,2*b));match={r['im']:j for j,r in enumerate(p.rows)}
    count=0
    for i,r in enumerate(raw):
        if int(r['shared'])<=0:continue
        j=match[r['partner']]
        assert r['mjd']==p.rows[j]['mjd']and r['band']==p.rows[j]['band']
        y=np.array([float(r[k])for k in ('crossEE','crossEN','crossNE','crossNN')]).reshape(2,2)
        off[2*i:2*i+2,2*j:2*j+2]=scale*p.meta['scale']*y@W.T
        count+=1
    assert count==dict(w23=0,w30=36,w33=24)[key]
    if mode=='shared':
        off+=np.kron((nightid[:,None]==p.night)*night*p.meta['night']*.75,V.T)
    if mode=='separate':off*=0.
    vals=np.linalg.eigvalsh(np.block([[C,off],[off.T,p.C]]))
    assert vals.min()>0.
    diag=np.sqrt(C.diagonal()[:,None]*p.C.diagonal()[None])
    return SimpleNamespace(n=n,t=t,obs=pos.ravel(),X=X,U=U,band=ids,C=C,K=np.linalg.inv(C),off=off,
        night=nightid,rows=raw,logdet=np.linalg.slogdet(C)[1],scale=scale,mode=mode,
        meta=dict(nA=n,nB=b,nights=len(set(nightid)),mixed=count,minval=vals.min(),maxcorr=peak(off/diag),frame=chk))
class Photocentre:
    """Flux fraction hyperparameters give a common and filter offset."""
    def __init__(self,p,obj,primary=True,mode='paired'):
        self.obj=obj
        self.p=p
        self.f=f=obj['arc'].L
        self.F=obj['d']['frac']
        self.x=p.X[:,[0,1,2,3,5]]
        self.g=np.repeat(p.U,2,axis=0)
        self.r=predict(obj['d']['h'],p.t).reshape(len(self.F),-1)
        # Parameterize additive shifts in f by the local derivative
        # df/d log(flux ratio). They are shared across all observations
        # in a passband. Test the wings explicitly, especially for W23.
        if primary:
            c,d=(.25,.20)if mode!='free'else(.42,.32)
            c*=f*(1.-f);d*=f*(1.-f)
        else:c,d=(.05,.04)
        if mode=='fixed'and primary:c=d=0.
        I=np.eye(self.g.shape[1])
        self.root=np.linalg.cholesky(d*d*I+c*c*np.ones_like(I))if d else np.zeros((len(I),0))
        self.center=np.full(len(I),f)
        # A positional measurement in J/H/Ks does not have the same
        # flux fraction as the Gaia or individual PS1 measurements.
        # Use a broad independent response, with alternate centres.
        if getattr(p,'infrared',False):
            power={'sameIR':1.,'equalIR':0.}.get(mode,.60)
            fi=1./(1.+((1.-f)/f)**power)
            self.center[-1]=fi
            si=min(.15,.34*min(fi,1.-fi))
            self.root=block_diag(self.root[:-1,:-1],np.array([[si]]))
        self.change=self.g@(self.center-f)
        self.G=self.g@self.root
        self.ncol=self.G.shape[1]
        self.width=np.hypot(c,d)
    def difference(self,cal,signal=None):
        y=self.p.obs-cal[:,:5]@self.x.T-(self.f-self.F)[:,None]*self.r
        r=self.r
        if signal is not None:
            q=predict(signal,self.p.t).reshape(len(cal),-1)
            y-=self.obj['beta']*q
            r=r-q if self.obj['which']==1 else r+q
        y-=self.change*r
        return y,r
def logpdf(v,C):
    return -.5*(len(C)*np.log(2.*np.pi)+np.linalg.slogdet(C)[1]+v@np.linalg.solve(C,v))
def joined_covariance(a,b):
    return np.block([[a.C,a.off],[a.off.T,b.C]])
def optical(key,mode):
    b=plate(key,mode if mode in ('wide','formal')else 'reference')
    a=primary(key,b,mode)
    if mode in ('long','flagged','sameIR','equalIR','IRonly'):
        return infrared(key,a,b,mode)
    if mode.startswith('omit'):
        a=without(a,list(map(int,mode[4:].split('_'))))
    return a,b

class Single:
    """One PS1 light centre on A and one unresolved single source on B.

    First eliminate the Gaussian calibration of B at every B noise
    node, holding A's sampled Gaia calibration fixed. Then integrate
    the uncertain PS1 flux fractions. Check in data space separately.
    """
    def __init__(self,key,a,B,mode='paired'):
        p,q=optical(key,mode)
        self.p=p;self.q=q
        self.a=t=Photocentre(p,a,True,mode)
        self.m=PlateCompanion(B,q);self.B=B
        self.m0=m=B.linear
        self.N=2*p.n
        self.X=X=np.r_[np.zeros_like(p.X),q.X]
        self.C=C=joined_covariance(p,q)
        self.K=K=np.linalg.inv(C)
        self.H=H=X.T@K
        self.S=S=np.linalg.inv(np.linalg.inv(m.c)+H@X)
        self.L=np.linalg.cholesky(S)
        self.V=np.concatenate(list(m.B.transpose(0,2,1)@self.L),axis=1)
        self.ln=m.ln+.5*(np.linalg.slogdet(S)[1]-np.linalg.slogdet(m.c)[1]-np.linalg.slogdet(C)[1]-len(C)*np.log(2.*np.pi))
        self.err=0.
        self.equal=peak(self.K@C-np.eye(len(C)))
        self.cross=peak(p.off)
        self.color=None
    def solve(self,ca,sa=None,sb=None,test=False,details=False):
        x=self.m0
        pa=ca[:,4]
        y,r=self.a.difference(ca,sa)
        diff=(pa-self.B.plx)[:,None]
        u=self.B.u-diff*self.B.pf
        z=self.m.shift-diff*self.m.vec
        if sb is not None:
            b1,b2=self.m.project(sb)
            u-=b1;z-=b2
        v=np.c_[y,z];L=self.L
        h=len(u);m=len(x.j)
        q=(u@self.V).reshape(h,m,-1)+np.einsum('ni,kij->nkj',v@self.H.T,L)
        g=v@self.K
        l=self.ln+.5*((q*q).sum(2)-(u*u)@x.w.T-np.sum(g*v,1)[:,None])
        N=self.N;col=self.a.ncol;idc=np.eye(col)
        cm=np.zeros((h,col))
        s0=u[:8] if test else None
        tt=x.terms(s0) if test else None
        self.err=max(self.err,self.equal)
        if details:self.plx=np.zeros(h)
        for i in range(0,h,192):
            s=slice(i,i+192);nb=len(y[s])
            X=r[s,:,None]*self.a.G[None]
            T=self.H[:,:N]@X
            if col:
                Y=X.transpose(0,2,1)
                Q=idc+Y@self.K[:N,:N]@X
                t=Y@g[s,:N,None]
                # L^T T is the cross-term in the normalized B offsets.
                R=L.transpose(0,2,1)[None]@T[:,None]
                b=t[:,None]-R.transpose(0,1,3,2)@q[s,:,:,None]
                D=Q[:,None]-R.transpose(0,1,3,2)@R
                w=np.linalg.solve(D,b)
                sig,val=np.linalg.slogdet(D)
                assert sig.min()>0.
                l[s]+=.5*(np.sum(b[...,0]*w[...,0],axis=2)-val)
                if details:
                    eta=np.exp(l[s]-logsumexp(l[s],axis=1)[:,None])
                    cm[s]=np.sum(eta[:,:,None]*w[...,0],1)
                    f=q[s]-(R@w)[...,0]
            elif details:
                eta=np.exp(l[s]-logsumexp(l[s],axis=1)[:,None]);f=q[s]
            if details:
                self.plx[s]=pa[s]+np.sum(eta*np.sum(L[None,:,5]*f,axis=2),axis=1)
            if test and i==0:
                for k in (0,1,4):
                    D=self.C.copy();D[:N,:N]+=X[k]@X[k].T
                    js={0,m-1,m//2,int(np.argmax(l[k]))}
                    for j in js:
                        U=D+self.X@x.c[j]@self.X.T
                        d=v[k]-self.X@(x.M[j]@u[k])
                        lp=tt[k,j]+logpdf(d,U)
                        self.err=max(self.err,abs(lp-l[k,j]))
                        if details and col:
                            cm0=X[k].T@np.linalg.solve(U,d)[:N]
                            self.err=max(self.err,peak(cm0-w[k,j,:,0]))
                    assert self.err<2.e-6,self.err
        if details:self.color=self.a.center+cm@self.a.root.T
        return logsumexp(l,axis=1)

class Double:
    """Two unresolved PS1 positions, each made of two Gaia components.

    Integrate both Gaia sky covariances, both optical flux fractions and
    the two-distance likelihood jointly. The final pseudo-observation
    is the parallax difference with a zero mean systematic error.
    """
    def __init__(self,a,b,A,B,mode='paired',sig=.15):
        self.p=p=optical('w33',mode)
        self.a=Photocentre(p[0],a,True,mode)
        self.b=Photocentre(p[1],b,False,mode)
        self.A=A;self.B=B
        self.N=2*p[0].n;self.s=2.*sig*sig
        self.C=block_diag(joined_covariance(*p),np.array([[self.s]]))
        self.K=np.linalg.inv(self.C)
        self.ln=-.5*((len(self.C)-1)*np.log(2.*np.pi)+np.linalg.slogdet(self.C)[1]-np.log(self.s))
        self.err=peak(self.K@self.C-np.eye(len(self.C)))
        self.c1=self.a.ncol;self.c2=self.b.ncol
        self.width=10+self.c1+self.c2
    def solve(self,ca,cb,sa=None,sb=None,test=False,details=False):
        a=self.a;b=self.b
        ua,ra=a.difference(ca,sa)
        ub,rb=b.difference(cb,sb)
        y=np.c_[ua,ub,cb[:,4]-ca[:,4]]
        n=len(y);N=self.N
        val=np.empty(n);I=np.eye(self.width)
        if details:m=np.empty((n,self.width))
        for i in range(0,n,192):
            s=slice(i,i+192);h=len(y[s])
            z=np.zeros((h,len(self.C),self.width))
            z[:,:N,:5]=a.x@self.A.S[s]
            z[:,N:-1,5:10]=b.x@self.B.S[s]
            z[:,:N,10:10+self.c1]=ra[s,:,None]*a.G
            z[:,N:-1,10+self.c1:]=rb[s,:,None]*b.G
            z[:,-1,:5]=self.A.S[s,4];z[:,-1,5:10]=-self.B.S[s,4]
            D=z.transpose(0,2,1)@self.K
            U=I+D@z
            r=D@y[s,:,None]
            w=np.linalg.solve(U,r)
            sign,logdet=np.linalg.slogdet(U);assert sign.min()>0.
            val[s]=self.ln+.5*((w[:,:,0]*r[:,:,0]).sum(1)-logdet-((y[s]@self.K)*y[s]).sum(1))
            if details:m[s]=w[:,:,0]
            if test and not i:
                for j in (0,3,5,int(np.argmax(logdet))):
                    V=self.C+z[j]@z[j].T
                    lp=logpdf(y[j],V)+.5*np.log(2.*np.pi*self.s)
                    self.err=max(self.err,abs(val[j]-lp),peak(w[j,:,0]-z[j].T@np.linalg.solve(V,y[j])))
                assert self.err<2.e-6,self.err
        if details:
            self.color=a.center+m[:,10:10+self.c1]@a.root.T
            self.colorB=b.center+m[:,10+self.c1:]@b.root.T
            self.plx=cb[:,4]+np.sum(self.B.S[:,4]*m[:,5:10],1)
        return val


def infrared(key,p,q,mode):
    rows=[r for r in rd(F/'joint/infrared.csv')if r['key']==key]
    assert [r['side']for r in rows]==['A','B']
    off=p.off
    for name,src,r in zip('AB',(p,q),rows):
        # Mark data rejected by the catalogue as a sensitivity branch.
        if not int(r['usable']) and mode!='flagged':continue
        if mode=='IRonly':
            src.n=0;src.obs=src.obs[:0];src.rows=[];src.t=src.t[:0]
            src.C=src.C[:0,:0];src.X=src.X[:0];src.U=src.U[:0,:0];src.band=src.band[:0];src.night=src.night[:0]
        x=lambda k:float(r[k])
        C=np.array([[x('var_e'),x('cov')],[x('cov'),x('var_n')]])
        src.C=block_diag(src.C,C)
        src.obs=np.r_[src.obs,x('east0'),x('north0')]
        src.X=np.vstack([src.X,[[1.,0.,x('t'),0.,0.,x('pfE')],[0.,1.,0.,x('t'),0.,x('pfN')]]])
        src.U=block_diag(src.U,np.ones((1,1)))
        src.band=np.append(src.band,'K');src.t=np.r_[src.t,x('t')]
        src.n+=1
        jd=x('jd')-2400000.5
        src.night=np.append(src.night,np.floor(jd))
        src.rows=src.rows+[dict(im='2MASS',mjd=jd,band='K',nref=r['n_used'])]
        src.K=np.linalg.inv(src.C);src.logdet=np.linalg.slogdet(src.C)[1]
        src.infrared=True
    p.off=np.zeros((len(p.C),len(q.C)))
    if mode!='IRonly':p.off[:len(off),:off.shape[1]]=off
    if getattr(q,'infrared',False):
        p.off[-2:,-2:]=np.array([float(rows[0][u])for u in ('crossEE','crossEN','crossNE','crossNN')]).reshape(2,2)
    if mode=='IRonly':assert key!='w30'
    p.meta.update(nA=p.n,nB=q.n,nights=len(set(p.night)),mixed=p.meta['mixed']+int(getattr(q,'infrared',False)),
        minval=np.min(np.linalg.eigvalsh(joined_covariance(p,q))),
        maxcorr=peak(p.off/np.sqrt(p.C.diagonal()[:,None]*q.C.diagonal())))
    return p,q
def without(p,days):
    a=np.where(~np.isin(p.night,days))[0]
    idx=np.c_[2*a,2*a+1].ravel()
    assert len(a)<p.n
    p.rows=[p.rows[i]for i in a];p.n=len(a)
    p.night=p.night[a];p.U=p.U[a]
    p.t=p.t[a];p.X=p.X[idx];p.obs=p.obs[idx]
    p.off=p.off[idx]
    p.C=p.C[np.ix_(idx,idx)]
    p.K=np.linalg.inv(p.C);p.logdet=np.linalg.slogdet(p.C)[1]
    p.meta.update(nA=p.n,nights=len(set(p.night)),mixed=sum(int(r['shared'])>0 for r in p.rows))
    return p

