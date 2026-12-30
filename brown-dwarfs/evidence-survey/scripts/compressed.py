"""Compare the same imaging and RV likelihood with different information
retained from Gaia. Never append a Gaia summary to the epochs. These are
linear projections of DR4 transits, not independent historical solutions.
"""
import sys,os
os.environ['BD_LINKS']='surface';os.environ['BD_LOCATION']='1';os.environ['BD_COMPRESS']='1'
import sample
from sample import *
from draws import list_results,write,probability,quant,ess
from scipy.linalg import orth
lib.project.argtypes=[ptr,ct.c_int,ptr,ptr,ct.c_int];lib.project.restype=None
stops=51544.5+(np.array([2016.3914678,2017.4041495])-2000.)*YR
full=['archive206.adapt','h72946.adapt','cal.main','hr7672.adapt','h984early.adapt','all.main']
IDs=['206893','72946','4747','190406','984','13724']
modes=['raw','single','series','early','curve','onlyHip','onlyGaia','harmonic','pitch','strict']
def basis(q):
    # Direct column scaling lets the orthogonal rank test identify
    # all information duplicated by the nested mission windows.
    n=np.linalg.norm(q,axis=0)
    return orth(q[:,n>1.e-15]/n[n>1.e-15],rcond=3.e-11).T
def make(m,tag):
    data=m.d
    N=m.ng;D0=data['Cg'][:N,:N].copy()
    U=(m.group[:,None]==m.group).astype(float)
    A=data['H'][:N]
    t=data['tg'][:N];dt=(t-57936.375)/YR
    H=np.column_stack((A,data['pf'][:N]))
    assert np.all(data['H'][N:,-1]==0.) and np.linalg.matrix_rank(H)==6
    P=np.eye(N)
    C=D0+.03**2*U
    if tag in ('single','series','early','curve','pitch'):
        # Use fixed GLS weights to define a fixed data product. The
        # actual covariance of this product varies with attitude jitter.
        if tag=='curve':H=np.c_[H,A[:,:2]*dt[:,None]**2]
        if tag=='pitch':
            H=np.c_[H,A[:,:2]*dt[:,None]**2,A[:,:2]*dt[:,None]**3]
        def normal(end):
            use=t<=end
            W=np.zeros_like(H)
            W[use]=np.linalg.solve(C[np.ix_(use,use)],H[use])
            return W
        stack={'series':[*stops,1.e10],'early':list(stops)}.get(tag,[1.e10])
        P=basis(np.hstack([normal(end) for end in stack]))
    if tag=='onlyHip':P=P[:0]
    if tag=='harmonic':
        u=np.arctan2(A[:,0],A[:,1])
        H=.05*np.c_[np.sin(3*u),np.cos(3*u),np.sin(5*u),np.cos(5*u)]
        D0+=H@H.T
    if tag=='strict':
        # The input still has the full dimension in this mode. A
        # different CCD selection is loaded before Model construction.
        assert data['alternative']
    if tag not in modes:raise KeyError(tag)
    R=P@D0@P.T
    if len(P):
        Q=chol(R)@P
        w,V=np.linalg.eigh(Q@U@Q.T)
        assert w.min()>-1.e-6
        w=np.maximum(0.,w)
        Q=V.T@Q
        np.testing.assert_allclose(Q@D0@Q.T,np.eye(len(Q)),atol=1.e-8)
        np.testing.assert_allclose(Q@U@Q.T,np.diag(w),atol=1.e-7)
    else:w=np.empty(0);Q=P
    return P,D0,U,np.ascontiguousarray(Q),np.ascontiguousarray(w)
def change(d,k,tag):
    if tag!='strict':return d
    a=dict(d)
    with np.load(D/'inputs'/'gaia'/(k+'.npz')) as c:
        for col in ('tg','s','c','yg','pf','H','ng','Cg','transits'):a[col]=c[col]
    a['alternative']=1
    return a
class Trial(Model):
    def __init__(self,k,tag,data=None):
        src=change(config(k) if data is None else data,k,tag)
        super().__init__(k,data=src)
        self.tag=tag
        self.P,self.base,self.U,self.Q,self.v=make(self,tag)
        self.khip=tag!='onlyGaia'
        self.length=len(self.Q)
        lib.project(self.ptr,self.length,addr(self.Q),addr(self.v),int(self.khip))
        self.H=self.d['H']
        self.kcoef=5 if self.length else 4
    def whiten(self,s):
        # Proposal only. Preserve the separate image rows expected
        # by sample.proposal, and the original prediction-vector length.
        im=self.d['keep']
        C=self.covariance(s)
        i=chol(C[self.icol,self.icol][np.ix_(im,im)])
        z=np.zeros((len(i),len(im)));z[:,im]=i
        A=self.Q/np.sqrt(1.+s[2]**2*self.v)[:,None]
        B=chol(C[self.acol,self.acol][self.ng:,self.ng:]) if self.khip else np.empty((0,self.nh))
        def residual(W,H):
            U=np.linalg.qr(W@H)[0]
            return W-U@(U.T@W)
        M=residual(block_diag(A,B),self.H[:,:self.kcoef])
        V=residual(chol(C[self.rcol,self.rcol]),self.offset)
        return block_diag(z,M,V),0.
    def design_check(self):
        # A common astrometric fit can absorb only combinations in its
        # columns. A waveform lying in those columns should lose no
        # purely Gaia information under the single-window projection.
        G=self.d
        ref=np.c_[G['H'][:self.ng],G['pf'][:self.ng]]
        C=self.base+.03**2*self.U;A=self.Q@ref
        F=ref.T@np.linalg.solve(C,ref)
        E=A.T@(A/(1.+.03**2*self.v[:,None]))
        loss=np.linalg.norm((F-E)/np.sqrt(np.outer(F.diagonal(),F.diagonal())))
        if self.tag not in ['early','onlyHip']:assert loss<1.e-7,(self.tag,loss)
        return loss
    def dense(self,x,h,s):
        # Work in the unrotated data combinations, Cholesky + QR. Add
        # the known volume change to compare normalized determinants.
        z=self.predict(x,h)[0][self.acol]-self.d['yg']
        P=self.P;d=self.d;g=self.ng;k=self.kcoef
        C=P@(self.base+s[2]**2*self.U)@P.T
        H=P@self.H[:g,:k];y=P@z[:g]
        if self.khip:
            C=block_diag(C,d['Cg'][g:,g:])
            H=np.vstack((H,self.H[g:,:k]));y=np.r_[y,z[g:]]
        L=chol(C);a,b=np.linalg.qr(L@H);R=L@y
        V=R-a@(a.T@R)
        ld=2.*(np.log(abs(np.diag(b))).sum()-np.log(np.diag(L)).sum())
        ld-=np.linalg.slogdet(P@self.base@P.T)[1] if len(P) else 0.
        return V@V,ld
    def info(self):
        n=self.ng;t=self.d['tg'][:n]
        return dict(hd=self.k,mode=self.tag,N=n,keep=self.length,hip=self.nh*int(self.khip),
                    dr2=int(sum(t<=stops[0])),dr3=int(sum(t<=stops[1])),
                    blocks=len(np.unique(self.group)),loss_check=self.design_check())
def check(k,n=5):
    rows=[]
    rng=np.random.default_rng(731817)
    for mode in modes:
        m=Trial(k,mode);base=Model(k,data=m.d)
        err=[];control=[];identity=[]
        for i in range(n):
            x=m.w0.copy()
            z=rng.uniform(0.,1.,7)
            p=np.array([np.log(10.*100.**z[0]),np.log(.05*120.**z[1]),z[2]*.65,z[3]*2.-1.,*(2.*np.pi*z[4:])])
            L=np.cbrt((x[-4 if m.known else -3]*MJ)**2*x[-3 if m.known else -2])
            q=p.copy();q[1]-=np.log(L)
            s=m.standard.copy();s[2]=.004*50.**rng.random()
            for h,t in [('',x),('A',np.r_[x,p]),('B',np.r_[x,q]),('AB',np.r_[x,p,q])]:
                value,o=m.score(t,h,s)
                assert value>-1.e80,(k,h)
                a,b=m.dense(t,h,s)
                err.append([abs(a-o[15]),abs(o[18]-b)])
                v,h0=base.score(t,h,s)
                if mode in ('raw','strict'):
                    dz=.5*np.linalg.slogdet(m.base)[1]
                    control.append(abs(value-v-dz))
                if h=='B':
                    lib.link_motion.argtypes=[ptr,ct.c_int];lib.link_motion.restype=None
                    lib.link_motion(m.ptr,15)
                    st=m.score(np.r_[x,p],'A',s)[0];w=m.score(t,h,s)[0]
                    identity.append(abs(st-w));lib.link_motion(m.ptr,0)
        err=np.max(err,axis=0)
        rec=dict(**m.info(),n=4*n,chi=err[0],ld=err[1],match=max(identity),full=max(control,default=0.))
        print(k,mode,m.length,err,rec['full'],flush=True)
        assert max(err[0],err[1],rec['match'],rec['full'])<1.e-5,rec
        rows.append(rec)
    return rows
def token_name(token,tag):
    return 'summary_'+token.replace('.','_')+'_'+tag
def model(token,tag,r):
    from map_fit import setup,config_map
    key,cas=token.split('.')
    k,_=setup(key)
    return Trial(k,tag,data=config_map(key,cas,r%3))
def runfit(token,tag,r,live,j=0):
    import hashlib
    m=model(token,tag,r)
    dest=token_name(token,tag)
    # Fixed ordering lets list_results select the matching null by r.
    seed=100000000+100000*r+int.from_bytes(hashlib.sha256(dest.encode()).digest()[:3],'big')%100000
    seed+=j*1000000
    sample.run(m.k,j,seed,live+r*40,['rwalk','rslice','rwalk'][r%3],[1.,.95,1.04][r%3],folder=dest,tol=.09,walks=58,instance=m,hill=.4 if j else 0.)
    import json
    f=D/'outputs'/dest/(m.k+'_M'+str(j)+'_'+str(seed))
    z=json.loads(f.with_suffix('.json').read_text())
    with np.load(f.with_suffix('.npz')) as w:
        W=probability(w['lw'])
        n=m.nw+7*len(HOSTS[j])
        i=np.random.default_rng(seed).choice(len(W),36,p=W)
        X=w['x'][i]
        value,M=m.batch(X,HOSTS[j])
        assert np.max(abs(M-w['meta'][i]))<1.e-5
        e=max([max(abs(np.array(m.dense(x[:n],HOSTS[j],x[n:]))-p[[15,18]])) for x,p in zip(X,M)])
        assert e<.0002,e
        row=dict(**m.info(),token=token,rep=r,j=j,seed=seed,lnZ=z['logz'],err=z['err'],live=z['nlive'],
            seconds=z['elapsed_s'],effective=ess(W),posterior_check=e)
        for key,v in dict(plx=w['meta'][:,7],MA=w['meta'][:,4],MB=w['meta'][:,5],attitude=w['x'][:,n+2]).items():
            for a,b in zip(('05','50','95'),quant(v,W,[.05,.5,.95])):row[key+a]=b
    write(f'compress_fit_{dest}_{r}' if not j else f'compress_orbit_{dest}_{r}_{j}',[row])
def compare(token,tag,r,order,window,marker):
    import matched_forward as mf
    alt=model(token,tag,r%3),token_name(token,tag)
    mf.one(token,r%3,tag+'-'+marker,window,order,'blend',.001,.46,14,40,r,alternative=alt)
def main():
    task=sys.argv[1]
    if task=='smoke':
        import matched_forward as mf
        from map_fit import folder,setup,config_map
        ix=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
        token=full[ix];key,cas=token.split('.')
        k,_=setup(key)
        for s in ['single','series','onlyHip','harmonic','strict','raw']:
            m=model(token,s,0);g=Posterior(m,'');jac=g.verify(n=400)
            assert jac<2.e-4
            print(token,s,g.cost,jac,flush=True)
        base=folder(key,cas)
        path,a=list(list_results(k,0,[base]))[0]
        with np.load(path) as f:
            x=f['x'][-72:]
            check=m.batch(x,'')[1]
            old=f['meta'][-72:]
            e=check[:,21]-old[:,21]-.5*np.linalg.slogdet(m.base)[1]
            assert np.max(abs(e))<2.e-5
        mf.one(token,0,'smoke','full',12,'blend',.001,.46,14,40,0,alternative=(m,base))
        return
    if task=='check':
        ids=sys.argv[3].split(',') if len(sys.argv)>3 else IDs
        rows=[r for k in ids for r in check(k)]
        write('compress_verify_'+sys.argv[2],rows);return
    a=sys.argv[2].split(',');b=sys.argv[3].split(',')
    ix=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    if task=='orbits':
        ix,pos=divmod(ix,4)
    r,j=divmod(ix,len(a)*len(b));u,v=divmod(j,len(b))
    if task=='orbits':
        runfit(a[u],b[v],r,int(sys.argv[4]),pos+1)
    elif task=='bridge':
        from map_edges import analysis
        token=a[u]
        tag=b[v]
        k,cas=token.split('.')
        m=model(token,tag,r)
        analysis(k,cas,r,int(sys.argv[4]),alternative=(m,token_name(token,tag),tag))
    elif task=='fit':runfit(a[u],b[v],r,int(sys.argv[4]))
    else:compare(a[u],b[v],r,int(sys.argv[4]),sys.argv[5],sys.argv[6])
if __name__=='__main__':main()
