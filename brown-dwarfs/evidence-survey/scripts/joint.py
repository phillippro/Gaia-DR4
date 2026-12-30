"""Likelihood interface, osculating states, and a second dense covariance implementation."""
from pathlib import Path
import numpy as np, ctypes as ct, os
from scipy.linalg import solve_triangular,block_diag
D=Path(__file__).resolve().parents[1]
IDS=['206893','4747','984','182488','72946','190406']
HOSTS=['','A','B','AB','AA']
REFS={'4113':60000.,'176535':60000.,'112863':60000.,'206505':60000.,'33632':60000.,'19467':60000.,'42581':58000.,'174429':60000.,'13724':60000.,'206893':59900.,'4747':60000.,'984':59876.,'182488':56800.,'72946':59200.,'190406':60000.}
MJ=1047.35;YR=365.25;AU=149597870700.
ptr=ct.c_void_p;dbl=ct.c_double;ch=ct.c_char_p
_compiled=({'1':'links.so','hill':'physical.so','era':'era.so','robust':'robust.so','flex':'flex.so','more':'extended.so','activity':'activity.so','fringe':'fringe.so','surface':'surface.so'}.get(os.environ.get('BD_LINKS'),'orbit.so'))
if os.environ.get('BD_GL_PROPOSAL')=='1':
    assert _compiled=='extended.so'
    _compiled='gl_proposal.so'
if os.environ.get('BD_LINKS')=='three':
    _compiled='three.so'
    HOSTS.append('AAB')
if os.environ.get('BD_SPIN')=='1':
    assert _compiled=='activity.so'
    _compiled='spin.so'
if os.environ.get('BD_SEASON')=='1':
    assert _compiled=='activity.so'
    _compiled='badnight.so' if os.environ.get('BD_BADNIGHT')=='1' else 'season.so'
    HOSTS.append('AAB')
if os.environ.get('BD_LOCATION')=='1':
    assert _compiled in ('surface.so','season.so','badnight.so')
    _compiled='loc_'+_compiled
if os.environ.get('BD_COMPRESS')=='1':
    assert _compiled=='loc_surface.so'
    _compiled='compressed.so'
if os.environ.get('BD_MJ')=='1':
    assert _compiled in ('flex.so','fringe.so','orbit.so')
    _compiled='mj_'+_compiled
lib=ct.CDLL(str(D/'lib'/_compiled))
for name,res,args in [('setup',ptr,[ptr]),('release',None,[ptr]),('single',dbl,[ptr,ptr,ch,ptr,ptr]),
    ('prediction',dbl,[ptr,ptr,ch,ptr,ptr]),('many',None,[ptr,ct.c_int,ct.c_int,ct.c_int,ptr,ch,ptr,ptr])]:
    f=getattr(lib,name);f.argtypes=args;f.restype=res
def addr(x):
    assert x.dtype==np.float64 and x.flags.c_contiguous
    return x.ctypes.data
def state(p,total,plx,t):
    a,e,i,w,O,M=p;n=2*np.pi*np.sqrt(total/a**3)
    M=M+n*t/YR
    E=M+e*np.sin(M)
    for _ in range(12):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    def rotate(X,Y):
        u=np.cos(w)*X-np.sin(w)*Y;v=np.sin(w)*X+np.cos(w)*Y
        return (np.sin(O)*u+np.cos(O)*np.cos(i)*v,np.cos(O)*u-np.sin(O)*np.cos(i)*v,np.sin(i)*v)
    x,y,z=rotate(a*(np.cos(E)-e),a*np.sqrt(1-e*e)*np.sin(E))
    r=a*n/(1.-e*np.cos(E))
    u,v,l=rotate(-r*np.sin(E),r*np.sqrt(1.-e*e)*np.cos(E))
    return np.array([x*plx,y*plx,u*plx,v*plx,z,l])
def to_state(x,ref,t0):
    p=np.array(x,copy=True)
    ma,mb=x[-4:-2] if len(x)==16 else x[-3:-1]
    mc=(x[14]/MJ if len(x)==16 else 0.)
    p[:6]=state(x[:6],ma+mc+mb/MJ,x[-1],t0-ref)
    if mc:
        p[6:12]=state(x[6:12],ma+mc,x[-1],t0-ref)
        p[:6]+=p[6:12]*mc/(ma+mc)
    return p
def chol(C):
    return solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True)
def inner(a,i,O,phase,P,h,w,e=0.,arg=0.):
    ma,mb=(w[12:14] if len(w)==16 else w[6:8]);tot=ma if h=='A' else mb/MJ
    m=a/w[-1]*tot**(2./3)*(YR/P)**(2./3)*MJ
    return np.r_[np.log(P),np.log(m if h=='A' else m/mb),e,np.cos(i),O,arg,phase]
def config(k):
    with np.load(D/'inputs'/f'{k}.npz',allow_pickle=False) as q:return dict(q)
def omit_image(d,mjd):
    ok=~np.isin(d['ti'],np.atleast_1d(mjd))
    assert not np.all(ok)
    s=np.repeat(ok,2)
    for key in ('ti','cams','bb'):d[key]=d[key][ok]
    for key in ('xy','keep'):d[key]=d[key][s]
    d['ci']=d['ci'][s][:,s]
    return d
class Model:
    def __init__(self,k,drop=None,data=None):
        k=str(k);self.k=k;self.t0=REFS[k];self.known=k=='206893'
        d=config(k) if data is None else data
        if drop is not None:omit_image(d,drop)
        self.d=d
        self.ref=float(d['ref']);self.w0=to_state(d['x0'],self.ref,self.t0)
        self.nw=len(self.w0)
        self.ng=ng=int(d['ng']);self.nh=nh=len(d['tg'])-ng
        self.ni=n=len(d['ti']);self.nr=len(d['tr']);self.nj=len(d['j0'])
        self.N=2*n+ng+nh+self.nr
        self.keep=np.r_[d['keep'],np.ones(self.N-2*n,bool)]
        self.y=np.r_[np.nan_to_num(d['xy']),d['yg'],d['yr']]
        self.isgr=d['cams']=='GRAVITY'
        other=np.unique(d['cams'][~self.isgr])
        cameras=np.r_['0,1',np.array(['GRAVITY']),other]
        cam=self.cam=(d['cams'][:,None]==cameras).argmax(1)
        option=0
        if d.get('era',False) and self.isgr.any():
            # Align 1 Jan of each Julian year. No data are within a day of a boundary.
            epochs=np.floor((d['ti'][self.isgr]-51544.)/365.25).astype(int)
            unique,cluster=np.unique(epochs,return_inverse=True)
            option=-len(unique)
            cam[~self.isgr]+=len(unique)-1
            cam[self.isgr]=cluster
            cameras=np.r_[np.array(['G'+str(y) for y in unique]),other]
            assert np.all((cam<len(unique))==self.isgr)
        ci=d['ci'];ix=np.arange(0,2*n,2)
        im=np.c_[d['ti'],self.y[:2*n].reshape(n,2),ci[ix,ix],ci[ix,ix+1],ci[ix+1,ix+1],cam,d['bb'],d['keep'][1::2]]
        group=self.group=np.cumsum(np.r_[0,np.diff(d['tg'][:ng])>4.])
        assert np.allclose(d['s'],d['H'][:,0]) and np.allclose(d['c'],d['H'][:,1])
        assert np.all(np.isfinite(d['H']))
        yc=d['yg']-d['H']@np.linalg.lstsq(d['H'],d['yg'],rcond=None)[0]
        ast=np.c_[d['tg'],yc,np.diag(d['Cg']),d['pf'],np.r_[group,np.zeros(nh)],d['H']]
        ii=d['ii'];self.offset=(ii[:,None]==np.arange(self.nj)).astype(float)
        assert (np.diff(d['tr'])[np.diff(ii)==0]>=0).all()
        phi=np.r_[0.,np.exp(-np.maximum(0.,np.diff(d['tr']))/10.)*(np.diff(ii)==0)]
        rc=d['yr']-self.offset@np.linalg.lstsq(self.offset,d['yr'],rcond=None)[0]
        rv=np.c_[d['tr'],rc,d['er']**2,phi,ii]
        packed=np.r_[n,ng,nh,self.nr,self.nj,len(cameras),int(self.known),option,self.t0,self.ref,d['ma'],d['sma'],
            im.ravel(),ast.ravel(),chol(d['Cg'][ng:,ng:]).ravel(),rv.ravel(),2234.]
        assert np.all(np.isfinite(packed))
        self.ptr=lib.setup(addr(packed));self.release=lib.release
        if k in ('42581','4113'):
            if os.environ.get('BD_LINKS') not in ('more','activity','three'):raise RuntimeError('The full image covariance requires an extended build')
            lib.set_ext_cov.argtypes=[ptr,ptr,ct.c_int];lib.set_ext_cov.restype=None
            extended=np.ascontiguousarray(ci,dtype=float)
            lib.set_ext_cov(self.ptr,addr(extended),2*n)
        if 'fringes' in d:
            assert os.environ.get('BD_LINKS')=='fringe'
            lib.add_fringe.argtypes=[ptr,ct.c_int,ct.c_int,ptr];lib.add_fringe.restype=None
            for i,u in d['fringes'].items():
                b=np.ascontiguousarray(u,dtype=float)
                assert b.ndim==2 and b.shape[1]==6 and len(b)<=20
                lib.add_fringe(self.ptr,int(i),len(b),addr(b))
        self.nshift=0
        if 'surfaces' in d:
            assert _compiled.removeprefix('loc_') in ('surface.so','season.so','badnight.so','compressed.so')
            lib.add_field.argtypes=[ptr,ct.c_int,ptr,ptr,ct.c_int];lib.add_field.restype=None
            self.buffers={};self.slots={}
            for i,(file,args) in d['surfaces'].items():
                tile=self.buffers[i]=np.load(file,mmap_mode='r')
                p=np.asarray(args,dtype=float)
                assert tile.flags.c_contiguous and tile.dtype==np.float32 and tile.shape==(int(p[1]),int(p[0]),int(p[0]))
                assert self.isgr[i] and self.d['keep'][2*i:2*i+2].all()
                slot=self.slots.setdefault(self.cam[i],len(self.slots))
                lib.add_field(self.ptr,i,tile.ctypes.data,addr(p),slot)
            self.nshift=2*len(self.slots)
        self.old=np.r_[np.zeros(6),d['j0']]
        self.standard=np.r_[.05,.75,.03,.35,.02,.45,d['jprior']]
        self.icol=slice(0,2*n);self.acol=slice(2*n,2*n+ng+nh);self.rcol=slice(self.acol.stop,None)
        self.A=block_diag(np.empty((2*n,0)),d['H'],self.offset)
    def __del__(self):
        if getattr(self,'ptr',None):self.release(self.ptr)
    def predict(self,x,h=''):
        x=np.ascontiguousarray(x,dtype=float)
        assert h in HOSTS and len(x)==self.nw+7*len(h)
        z=np.empty(self.N);m=np.zeros(23)
        p=lib.prediction(self.ptr,addr(x),h.encode(),addr(z),addr(m))
        if p<-1.e90:raise ValueError('outside prior bounds')
        return z,m,p
    def score(self,x,h='',s=None):
        if s is None:s=self.standard if not self.nshift else np.r_[self.standard,np.zeros(self.nshift)]
        x=np.ascontiguousarray(x,dtype=float);s=np.ascontiguousarray(s,dtype=float)
        assert h in HOSTS and len(x)==self.nw+7*len(h) and len(s)==6+self.nj+self.nshift
        m=np.zeros(23);r=lib.single(self.ptr,addr(x),h.encode(),addr(s),addr(m))
        return r,m
    def batch(self,X,h='',metadata=True):
        q=self.nw+7*len(h)
        X=np.ascontiguousarray(X,dtype=np.float64)
        assert X.ndim==2 and X.shape[1]==q+6+self.nj+self.nshift and h in HOSTS
        z=np.empty(len(X));m=np.zeros((len(X),23)) if metadata else None
        lib.many(self.ptr,len(X),X.shape[1],q,addr(X),h.encode(),addr(z),addr(m) if metadata else None)
        return z,m
    def covariance(self,s):
        c=self.d
        I=c['ci']+np.diag(np.repeat(np.where(self.isgr,s[0],s[1])**2,2))
        mask=self.cam[:,None]==self.cam
        I+=np.kron(mask*np.where(self.isgr,s[4],s[5])[:,None]**2,np.eye(2))
        A=c['Cg'].copy();A[:self.ng,:self.ng]+=s[2]**2*(self.group[:,None]==self.group)
        t=c['tr'];ids=c['ii']
        R=np.exp(-np.abs(t[:,None]-t)/10.)*(ids[:,None]==ids)*s[6:][ids,None]**2*s[3]
        R+=np.diag(c['er']**2+(1.-s[3])*s[6:][ids]**2)
        return block_diag(I,A,R)
    def whiten(self,s):
        C=self.covariance(s)[np.ix_(self.keep,self.keep)]
        W=chol(C);U,R=np.linalg.qr(W@self.A[self.keep])
        ld=2*(np.log(abs(np.diag(R))).sum()-np.log(np.diag(W)).sum())
        Y=np.zeros((len(W),self.N));Y[:,self.keep]=W-U@(U.T@W)
        return Y,ld
    def chi(self,x,s,h=''):
        W,ld=self.whiten(s);z,m,p=self.predict(x,h)
        r=W@(z-self.y)
        return r@r,ld,p-.5*(r@r+ld)

