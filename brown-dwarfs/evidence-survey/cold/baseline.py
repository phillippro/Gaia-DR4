"""Hold out PS1 to test the Gaia solution and then refit jointly.

One covariance includes local plate errors, shared filter, night and
frame shifts and a filter-dependent differential refraction vector.
"""
from curvature import *
import check
from scipy.linalg import solve_triangular,block_diag
engine.wd_attach_plate.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p]
engine.wd_attach_plate.restype=None
F=HERE/'field';OUT=HERE/'bridge'
def epochs(h,tags):
    if tags.intersection({'clear','resolved','seeing','bothPS'}):
        assert h.key=='w09'
        g=read(F/'clear09.csv')
        if 'resolved'in tags:g=[r for r in g if int(r['res'])]
        if 'bothPS'in tags:g=[r for r in g if int(r['paired']) and float(r['snr_c'])>=5.]
        if 'seeing'in tags:g=[r for r in g if float(r['fwhm'])<=1.2]
    else:g=[r for r in read(F/'corrected.csv') if r['key']==h.key]
    if 'red' in tags:g=[r for r in g if r['band']in 'zy']
    if 'bright' in tags:g=[r for r in g if float(r['snr'])>=15.]
    if 'unique' in tags:g=[r for r in g if int(r['nref'])>=8 and r['fallback']=='0']
    assert len(g)>=5
    p=[];band=[];night=[];Z=[];raw=[];v=[]
    # d(t)=1+a*t is the same first-order perspective correction as in Gaia.
    co=h.corr;d1=np.dot(h.data[:,0],h.data[:,8]-1.)/np.dot(h.data[:,0],h.data[:,0])
    scale=1.55 if h.key=='w21' else 1.30
    frame,colour,atm,tan=9.,11.,10.,15.
    if 'tight'in tags:scale=1.;frame,colour,atm,tan=4.,6.,5.,10.
    if 'loosePS'in tags:scale*=1.25;frame,colour,atm,tan=22.,22.,18.,30.
    for r in g:
        t=float(r['t']);d=1.+t*d1
        for j in (0,1):
            q=float(r['east0' if j==0 else 'north0'])
            pf=float(r['pfE'if j==0 else'pfN'])
            if 'medianPS' in tags:q=float(r['east' if j==0 else 'north'])-float(r['med_e'if j==0 else'med_n'])
            if 'rawPS'in tags:q=float(r['east' if j==0 else 'north'])
            # This is the deterministic shift subtracted in orbit.center.
            dy=co[j]+d*(co[4+2*j]+(co[2+j]+co[5+2*j])*t/Y)
            raw.append([t,1.-j,j,q-dy,1.,pf,0.,1.,d,0.,0.]);p.append(dy)
        a,b,c,e=ll.qrow(r,'var_e','var_n','cov','noise')
        v.append(np.array([[a,c],[c,b]])+np.eye(2)*(scale*e)**2)
        band.append(r['band']);night.append(int(float(r['mjd'])))
        Z.extend(ll.qrow(r,'ze','zn'))
    # Pairs of coordinates on the same image carry the off-diagonal term.
    C=block_diag(*v)
    G=np.asarray(band);N=np.asarray(night);W=np.equal.outer(G,G)
    H=np.equal.outer(N,N)
    C+=np.kron((frame**2+W*colour**2+H*atm**2),np.eye(2))
    C+=np.kron(W,np.ones((2,2)))*np.outer(Z,Z)*tan**2
    if 'halfPS' in tags or 'largerPS'in tags:
        for r in raw:r[-1]=-.5 if 'halfPS' in tags else .25
    if 'tm' in tags or 'wise'in tags or 'sdss'in tags:
        for table,flag in [('infrared','tm'),('wise','wise'),('sdss','sdss')]:
            if flag not in tags:continue
            data=[r for r in read(F/(table+'.csv'))if r['key']==h.key]
            assert data
            for r in data:
                a,b,c=ll.qrow(r,'var_e','var_n','cov')
                v=np.array([[a,c],[c,b]])
                t=float(r['t']);d=1.+t*d1
                if flag=='tm' and 'tmRaw' in tags:v+=np.eye(2)*60.**2
                for j in (0,1):
                    q=float(r['east0' if j==0 else 'north0'])
                    if flag=='tm' and 'tmRaw' in tags:q=float(r['east'if j==0 else'north'])
                    pf=float(r['pfE'if j==0 else'pfN'])
                    dy=co[j]+d*(co[4+2*j]+(co[2+j]+co[5+2*j])*t/Y)
                    colour=(-1. if 'noIR' in tags else -.5 if 'halfIR' in tags else 0.) if flag in ('tm','wise') else 0.
                    raw.append([t,1.-j,j,q-dy,1.,pf,0.,1.,d,0.,colour]);p.append(dy)
                C=block_diag(C,v);g.append(r)
            if flag=='wise':
                # Separate conservative WISE zero points for the alternating
                # scan directions, plus a single floor for the entire series.
                sense=np.array([int(r['sense'])for r in data])
                tail=np.s_[-2*len(data):,-2*len(data):]
                C[tail]+=np.kron(30.**2+35.**2*np.equal.outer(sense,sense),np.eye(2))
    return np.array(raw),np.array(p),C,g
class Plates(Curve):
    def __init__(self,c,m,extra=0):
        super().__init__(c,m,extra)
        assert not self.law and not self.ni and not len(self.rv)
        if 'ps' not in self.tags:return
        x,self.off,self.C,self.catalog=epochs(self,self.tags);d=len(x)
        self.ntail=d
        self.data=np.ascontiguousarray(np.vstack((self.data,x)))
        self.xy=[(k,np.vstack((y,np.zeros((len(x),4)))))for k,y in self.xy]
        self.ng+=d
        self.rebuild()
        assert self.nGaia==self.ng-d
        self.Linv=np.ascontiguousarray(solve_triangular(np.linalg.cholesky(self.C),np.eye(d),lower=True))
        self.engine.wd_attach_plate(self.ptr,d,self.Linv.ctypes.data)
    def design(self,c):
        self.decode(c)
        # Compute the orbit columns in vectorized Python, independent of C++.
        f=self.start
        t,u,v,_,_,_,_,b,d,_,_=self.data.T
        for j in self.members:
            p,e,m,s=self.Z[4*j:4*j+4]
            X=kepler(t,p,e,-p*m)
            col=np.ones(len(t));col[self.nGaia:]+=self.data[self.nGaia:,-1]
            self.cols[:,f:f+4]=s*np.c_[u*X[:,0],u*X[:,1],v*X[:,0],v*X[:,1]]*((b==j)*d*col)[:,None]
            f+=4
        X,y,C=check.design(self,self.u)
        Z=np.vstack((self.cols,np.zeros((len(y)-len(self.cols),self.extra))))
        if self.ng!=self.nGaia:C[self.nGaia:self.ng,self.nGaia:self.ng]=self.C
        return np.c_[Z,X],y,C
    def inspect(self,c):
        if 'ps' not in self.tags:return super().inspect(c)
        a=self.eval(c)
        D,y,C=self.design(c)
        A=solve_triangular(np.linalg.cholesky(C),np.c_[D,y],lower=True)
        J=np.zeros((self.extra,A.shape[1]))
        J[:,:self.extra]=np.eye(self.extra);A=np.vstack((A,J))
        Q,R=np.linalg.qr(A[:,:-1]);t=Q.T@A[:,-1]
        b=solve_triangular(R,t)
        r=A[:,-1]-A[:,:-1]@b
        l=-np.log(abs(np.diag(R))).sum()-.5*(np.linalg.slogdet(C)[1]+r@r+(len(y)-self.K)*np.log(T))
        dx=max(abs(a-l),abs(self.o[0]-r@r),np.max(abs(self.o[10:10+self.K]-b[self.extra:])))
        assert dx<2.e-5,(self.name,a,l,dx)
        return dx
    def predict(self,c,plain):
        # Direct conditional normal of held-out sky positions at fixed shape.
        # All dependent nuisance terms (including free TI) are integrated.
        D,y,C=self.design(c)
        tail=np.arange(self.nGaia,self.ng)
        obs=np.delete(np.arange(len(y)),tail)
        A=solve_triangular(np.linalg.cholesky(C[np.ix_(obs,obs)]),np.c_[D[obs],y[obs]],lower=True)
        J=np.zeros((self.extra,A.shape[1]));J[:,:self.extra]=np.eye(self.extra)
        A=np.vstack((A,J))
        Q,R=np.linalg.qr(A[:,:-1]);b=np.linalg.solve(R,Q.T@A[:,-1])
        f=D[tail];U=solve_triangular(R.T,f.T,lower=True).T
        L=np.linalg.cholesky(self.C+U@U.T);r=y[tail]-f@b
        z=solve_triangular(L,r,lower=True)
        l=-np.log(np.diag(L)).sum()-.5*(z@z+len(z)*np.log(T))
        a=self.eval(c)-plain.eval(c)
        assert abs(a-l)<2.e-5,(self.name,a,l)
        return abs(a-l),l,z,r
ls.Basis=Plates
def validate(k,flavour=''):
    rows=[]
    rnd=np.random.default_rng(nam('base_'+k))
    for q in ('','-bend','-bend-jerk','-bend-jerk-low','-bend-jerk-high','-angleB'):
        for m in (0,2):
            c=k+'-fine-deltaPi'+q
            h=Plates(c+'-ps'+flavour,m);p=Curve(c,m)
            errors=[];s=[]
            for i,z in enumerate(rnd.uniform(.01,.97,size=(5,h.npar))):
                if i==0:z[:2]=.19
                errors.append(h.inspect(z));s.append(h.predict(z,p)[0])
            rows.append(dict(case=c,m=m,n=len(errors),err=max(errors),conditional=max(s)))
    write(OUT/f'checks_{k}{flavour}.csv',rows)
    print(k,len(rows),max(x['err']for x in rows),max(x['conditional']for x in rows),flush=True)
def bridge(c,mode,model,r=0):
    # Evaluate the conditional predictive density at the actual earlier
    # positions, preserving the parameter weights of the Gaia-only analysis.
    h=Plates(c+'-ps'+mode,model);p=Curve(c,model);rng=np.random.default_rng(nam(f'{c}_{mode}_{model}_{r}'))
    if model==0:
        n=(104,141)[r]
        a,w=np.polynomial.legendre.leggauss(n)
        U=np.column_stack([q.ravel()for q in np.meshgrid((1.+a)/2.,(1.+a)/2.)])
        W=np.outer(w,w).ravel()*.25
        y=np.array([p.eval(u) for u in U]);wt=np.log(W)+y
        ln=logsumexp(wt);logw=wt-ln
    else:
        with np.load(base(c,model,r))as data:
            U=data['U'];ln=float(data['logz'])
            y=data['ll'];w=data['w']
            f=w>0.;U=U[f];y=y[f];logw=np.log(w[f])
    assert abs(logsumexp(logw))<1.e-8
    z=np.array([h.eval(u)for u in U])
    credit=z-y
    a=logsumexp(credit+logw);wt=np.exp(credit+logw-a)
    ix=rng.choice(len(U),16,p=np.exp(logw))
    idx=list(ix)+list(rng.choice(len(U),4,p=wt/wt.sum()))
    test,check2,zs,res=zip(*(h.predict(U[i],p)for i in idx))
    assert np.max(np.abs(credit[idx]-check2))<2.e-5
    d=dict(case=c,m=model,plate=mode or 'default',rep=r,n=len(h.catalog),
        days=np.ptp(h.data[:,0]),gaia=ln,pred=a,joint=ln+a,ess=1./sum(wt*wt),top=max(wt),
        n0=1./np.sum(np.exp(2.*logw)),err=max(test),chi2_med=np.median(np.sum(np.array(zs[:16])**2,axis=1)),
        chi2_n=len(zs[0]),rE=np.median(np.array(res[:16])[:,::2]),rN=np.median(np.array(res[:16])[:,1::2]))
    qstats(d,'predraw',np.exp(logw),credit)
    for j in h.members:
        qstats(d,'P'+'AB'[j],wt,h.period0[0]*np.exp(U[:,2+h.members.index(j)*4]*h.step))
    print(c,mode,model,r,len(h.catalog),ln,a,ln+a,d['ess'],d['rE'],d['rN'],flush=True)
    return d
def run(k,mode):
    c=k+'-fine-deltaPi'
    rows=[]
    for t,m in [('',0),('-bend',0),('-bend-jerk',0),('',2)]:
        for r in range(3 if m and k in ('w12','w21')else 2):
            rows.append(bridge(c+t,mode,m,r))
    write(OUT/f'pred_{k}{mode}.csv',rows)
def main():
    OUT.mkdir(exist_ok=True)
    idx=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    task=sys.argv[1];pieces=sys.argv[2].split(',');k=pieces[idx%len(pieces)]
    i=idx//len(pieces)
    if task=='check':return validate(k,'-'+sys.argv[3] if len(sys.argv)>3 else '')
    if task=='hold':return run(k,('' if sys.argv[3].split(',')[i]=='base' else '-'+sys.argv[3].split(',')[i]))
    if task=='curve':
        # Test equal polynomial priors under each change to the
        # measurements. Always integrate the identical A/B jitter laws.
        sets=sys.argv[3].split(',')
        c=k+'-fine-deltaPi-ps'+('' if sets[i]=='base' else '-'+sets[i])
        if 'floor20' in c:c=c.replace('-fine-','-')
        for suffix in ('','-bend-low','-bend','-bend-high','-bend-jerk-low','-bend-jerk','-bend-jerk-high'):
            # curvature.compare resolves Curve from the module namespace.
            import curvature as cr
            cr.Curve=Plates
            cr.compare(c+suffix,0,int(sys.argv[4]))
        return
    if task=='joint':
        s=sys.argv[3].split(',')
        r,j=divmod(i,len(s))
        c=k+'-fine-deltaPi-ps'+(''if s[j]=='base' else '-'+s[j])
        if 'floor20' in c:c=c.replace('-fine-','-')
        m=int(sys.argv[6])if len(sys.argv)>6 else 2
        return one(c,m,r+int(sys.argv[5]),int(sys.argv[4]))
    raise ValueError(task)
if __name__=='__main__':main()
