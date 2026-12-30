"""Link the two image binaries without treating relative astrometry
and absolute astrometry of the same visit as independent measurements.

The reference posterior has an independent pointing term for each
source and visit, sampled from the marginal noise likelihood. At each
observed pair of nearly simultaneous transits, correlate the pointing
errors. Integrate the entire new bivariate random effect analytically
conditional on those noise scales, and reweight the paired trajectories.
"""
from empirical_arc import *
from scipy.linalg import block_diag
from dataclasses import dataclass

def combine_times(a,b):
    t=(a.t[:,None]-b.t[None,:])*Y*86400.
    f=a.c.q.fov[a.c.q.first,None]==b.c.q.fov[b.c.q.first][None]
    i,j=np.where((abs(t)<12.)&f)
    assert len(i)==len(np.unique(i))==len(np.unique(j))
    assert len(i)==88
    return i,j,t[i,j]

def covariance_matrix(u,j,idx):
    m=u.met;n=u.n
    V=m.V[idx]
    assert m.V.shape==(2*n,n)
    return (V*(m.e*j*j/(1.+m.e*j*j)))@V.T
def pointing(u,x,j,idx):
    m=u.met;n=u.n
    g=(x@m.K+m.g)@m.V
    eff=1./(1.+j[:,None]**2*m.e)
    z=(j[:,None]*eff*g)@m.V[idx].T
    s=-np.sum(x*(.5*(x@m.K)+m.g),axis=1)
    ln=s+.5*np.sum(g*g*(j[:,None]**2*eff)+np.log(eff),axis=1)
    return z,ln
def direct(a,b,x,y,ja,jb,rho,i,j):
    # Independent check in original (unwhitened) pointing coordinates.
    C=np.zeros((a.n+b.n,a.n+b.n));np.fill_diagonal(C,np.r_[np.full(a.n,ja**2),np.full(b.n,jb**2)])
    C[i,a.n+j]=C[a.n+j,i]=rho*ja*jb
    D=block_diag(a.c.H[:a.n,:a.n],b.c.H[:b.n,:b.n])
    G=np.linalg.cholesky(C)
    p=np.eye(len(C))+G.T@D@G
    t=np.r_[(a.c.H@x+a.c.F)[:a.n],(b.c.H@y+b.c.F)[:b.n]]@G
    l0=-x@(.5*a.c.H@x+a.c.F)-y@(.5*b.c.H@y+b.c.F)
    return l0+.5*(t@np.linalg.solve(p,t)-np.linalg.slogdet(p)[1])

class Coupling:
    def __init__(self,pair,rho):
        self.rho=rho
        self.level=[]
        self.N=pair.N
        self.logdet=np.zeros(pair.N)
        for ix,U,V in pair.blocks:
            H=np.eye(len(U))-rho*rho*(V@U)
            sign,value=np.linalg.slogdet(H)
            assert sign>0
            self.logdet[ix]=value
            self.level.append((ix,np.linalg.inv(H),U,V))
    def solve(self,x,y):
        r=self.rho
        if r==0.:return np.zeros(self.N)
        z=-self.logdet.copy()
        for ix,ai,U,V in self.level:
            a=x[ix];b=y[ix]
            v=r*(b-r*a@V)@ai.T
            w=r*(a-v@U)
            z[ix]+=np.sum(a*v+b*w,axis=1)
        return z*.5
    def test(self,pair):
        score=self.solve(pair.za,pair.zb)
        expected=score+pair.la+pair.lb
        a=pair.a;b=pair.b
        ix=np.unique([0,len(score)-2,np.argmax(score),np.argmin(score)])
        error=max(abs(expected[k]-direct(a,b,pair.x[k],pair.y[k],pair.da['j'][k],pair.db['j'][k],self.rho,pair.i,pair.j)) for k in ix)
        assert error<1.e-6,error
        return error
def state_data(arc,source,rep,n,rng):
    file=BASE/'state'/f'{source}_{arc.code}_common_{rep}.npz'
    with np.load(file)as data:
        ix=rng.permutation(len(data['j']))[:n]
        d={k:data[k][ix]for k in ('mass','h','frac','ln','j','orig','cal')}
    x=arc.vector(arc.c.project(predict(d['h'],arc.t)),d['frac'])
    err=max(abs(arc.met.solve(x)-d['ln']))
    assert err<1.e-5,err
    return d,x,err
class Pair:
    def __init__(self,rep,N=12288,primary=None,src='depA'):
        self.rep=rep
        self.seed=zlib.crc32(f'pairs_{rep}_{N}'.encode())
        rng=np.random.default_rng(self.seed)
        self.a=a=Empirical('a1','common') if primary is None else primary
        self.b=b=Empirical('b1','common')
        self.da,self.x,e1=state_data(a,src,rep,N,rng)
        self.db,self.y,e2=state_data(b,'depB',rep,N,rng)
        self.err=max(e1,e2)
        self.N=N
        assert len(self.da['h'])==len(self.db['h'])==N
        self.i,self.j,self.dt=combine_times(a,b)
        ja=self.da['j'];jb=self.db['j']
        self.za,self.la=pointing(a,self.x,ja,self.i)
        self.zb,self.lb=pointing(b,self.y,jb,self.j)
        S={r:covariance_matrix(a,r,self.i)for r in np.unique(ja)}
        T0={r:covariance_matrix(b,r,self.j)for r in np.unique(jb)}
        self.blocks=[]
        for i,j in np.unique(np.c_[ja,jb],axis=0):
            ix=np.flatnonzero((ja==i)&(jb==j))
            self.blocks.append((ix,S[i],T0[j]))
        print('visits',a.n,b.n,len(self.i),'scale pairs',len(self.blocks),'posterior check',self.err,flush=True)
        self.random=rng.standard_normal((N,5))
    def lab(self):
        return dict(rep=self.rep,N=self.N,na=self.a.n,nb=self.b.n,paired=len(self.i),seed=self.seed,posterior_check=self.err,
              dt_min=min(abs(self.dt)),dt_max=max(abs(self.dt)),dt_median=np.median(abs(self.dt)),blocks=len(self.blocks))
    def sky(self,sigma):
        A=self.da['cal'];B=self.db['cal']
        # At fixed angular orbit, Keplerian mass rescales as parallax
        # to the power -3. The sampled mass boundaries are still in
        # angular units at the original nominal distance.
        eps=self.random
        pa=A[:,4];pb=B[:,4]
        sig=abs(sigma)
        p=.5*(pa+pb)+sig/np.sqrt(2.)*eps[:,0]
        # Positive sigma adds a parallax-consistency likelihood. Do
        # not add catalogue astrometry to the individual image fits.
        diff=pa-pb
        z=-.25*(diff/sig)**2 if sigma>0 else np.zeros(self.N)
        ma=self.da['mass']*(self.a.plx/p)**3
        mb=self.db['mass']*(self.b.plx/p)**3
        q=next(r for r in rd(P/'targets.csv')if r['key']=='w33')
        dist=float(q['sep'])*1000./p
        stars={v['source_id']:v for v in rd(P/'data/gaia.csv')}
        def basis(v):
            l,b=np.radians([float(v['ra']),float(v['dec'])]);x,y=np.cos(l),np.sin(l);w,h=np.cos(b),np.sin(b)
            return np.array([[-y,x,0.],[-x*h,-y*h,w],[x*w,y*w,h]])
        R=basis(stars[q['b_id']])@basis(stars[q['a_id']]).T
        va=np.c_[A[:,2:4],eps[:,1]*30.*p/4.74047]
        # Common radial velocity only affects the very small frame
        # rotation correction. Do not infer a wide orbital RV.
        delta=B[:,2:4]-(va@R.T)[:,:2]
        v=norm(delta)*4.74047/p
        esc=4.74047*np.sqrt(2.*T*T*(ma+mb)/(dist*J))
        return dict(pi=p,diff=diff,ma=ma,mb=mb,a1=ma*(1.-self.da['frac']),a2=ma*self.da['frac'],
            b1=mb*(1.-self.db['frac']),b2=mb*self.db['frac'],dist=dist,dE=delta[:,0],dN=delta[:,1],
            speed=v,escape=esc,ratio=v/esc),z

def summarize(w,values):
    q={}
    for k,v in values.items():qstats(q,k,v,w)
    for k in ('b1','b2'):
        q['p_'+k+'_80']=w@(values[k]<80.)
        q['p_'+k+'_13']=w@(values[k]<13.)
    q['below_esc']=w@(values['ratio']<1.)
    return q
def run_pair(tag,rep,pair=None):
    a=Pair(rep) if pair is None else pair
    rows=[]
    lab=a.lab()
    systems=[-.15,.08,.15,.30]
    for r in (-.9,-.6,-.3,0.,.3,.6,.9):
        c=Coupling(a,r);err=c.test(a)
        d=c.solve(a.za,a.zb)
        for sigma in systems:
            values,extra=a.sky(sigma)
            ell=d+extra
            w=np.exp(ell-logsumexp(ell))
            row=dict(tag=tag,**lab,rho=r,sys=sigma,verify=err,ell=meanlog(ell),base=meanlog(extra),ess=1./(w@w),peak=max(w),
                **summarize(w,values))
            qstats(row,'jA',a.da['j'],w);qstats(row,'jB',a.db['j'],w)
            row.update(ess_A=1./sum(np.bincount(a.da['orig'],weights=w)**2),ess_B=1./sum(np.bincount(a.db['orig'],weights=w)**2))
            rows.append(row)
        print(tag,rep,r,err,rows[-1]['ell'],rows[-1]['ma50'],rows[-1]['mb50'],rows[-1]['below_esc'],flush=True)
    f=WIN/tag;f.mkdir(exist_ok=True)
    save(f/f'link_{rep}.csv',rows)
if __name__=='__main__':run_pair(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
