"""How often can an explicit circular orbit beat the reported tau Ceti gain?

A feasible orbit gives a lower count. The split into the two senses of circular
motion gives a conservative upper count on exactly the same *finite grid*.
See Joint_null.md for the proof and the limits of this diagnostic.
"""
import numpy as np
import pandas as pd
from paths import EPOCH,Y,save,out
from joint import prepare,labels
from season import SEASONS

N=9999
SEED=2026122633
EPS=2.e-8  # leave comparisons within roundoff unresolved
SWAP=[0,1,2,3,5,4]  # the last pair now describes displacement, not velocity
BASES=[np.array([[1.,0.],[0.,1.],[0.,-h],[h,0.]])/np.sqrt(2.) for h in [1.,-1.]]
MODES=['groups','fixed_sky','leverage']

def dot(x,y):
    return np.einsum('ij,ij->i',x,y)

def norm(x):
    return np.sqrt(dot(x,x))

def realizations(blocks):
    """First row is observed. Store grouped sufficient statistics, not repeated data."""
    rng=np.random.default_rng(SEED)
    parts=[]
    for d in blocks:
        g=np.floor((d.t+EPOCH-SEASONS)/Y).astype(int) if d.rv else d.g
        values,loc=np.unique(g,return_inverse=True)
        M=(values[None,:]==g[:,None]).astype(float)*d.u[:,None]
        h=dot(d.U,d.U)
        assert np.all(h<1.)
        signs=2.*rng.integers(0,2,size=(N,len(values)))-1.
        condition=signs if d.rv else np.ones_like(signs)
        parts.append((d,M,(1.-h)**(-.5),signs,condition,loc))
    assert [p[0].key for p in parts]==['G','H','V']
    assert [p[1].shape[1] for p in parts]==[30,24,31]
    return parts

def statistics(P,parts,check=False):
    gram=np.zeros((6,6))
    score=np.zeros((1+len(MODES)*N,6))
    for d,M,lev,signs,cond,loc in parts:
        B=d.fixed([P,0.,0.])[:,SWAP]
        gram+=B.T@B
        # B is orthogonal to nuisance columns. Reprojecting the signed y
        # before its inner product with B gives the same cross term.
        C=M.T@B
        score[:1]+=d.u@B
        score[1:1+N]+=signs@C
        score[1+N:1+2*N]+=cond@C
        score[1+2*N:]+=signs@((M*lev[:,None]).T@B)
        if check:
            raw=d.raw([P,0.,0.])
            for a,f in [(signs[0],1.),(cond[0],1.),(signs[0],lev)]:
                u=a[loc]*d.u*f
                A=d.whiten(raw)
                Z=d.whiten(d.X)
                v=u-Z@np.linalg.lstsq(Z,u,rcond=None)[0]
                ref=np.zeros(6)
                ref[d.local]=A.T@v
                np.testing.assert_allclose(u@B,ref[SWAP],atol=1.e-9)
    assert np.all(gram[:4,4:]==0.)
    return gram,score

def feasible(F,f,z):
    """Complete the dominant face-on component f with the measured depth z.

    Make the smaller sky component exactly large enough to satisfy both
    constraints. Rows of S are the sky displacements at the two quadratures.
    """
    r=norm(f)
    s=norm(z)
    d=f/np.where(r==0.,1.,r)[:,None]
    d[r==0.,0]=1.
    O=(np.sqrt(2.)*(d@F.T)).reshape(-1,2,2)
    total=np.maximum(np.sqrt(2.)*r,s)
    den=np.where(total==0.,1.,total)
    a=(total+s*s/den)*.5
    T=a[:,None,None]*np.eye(2)-(z[:,:,None]*z[:,None,:])/den[:,None,None]
    S=T@O
    # Validate *every* constructed orbit, including the zero-amplitude limit.
    test=S@S.transpose(0,2,1)+z[:,:,None]*z[:,None,:]
    error=np.max(np.abs(test-a[:,None,None]**2*np.eye(2)),axis=(1,2))
    assert np.max(error/np.maximum(1.,a*a))<1.e-12
    return S.reshape(-1,4)

class Bounds:
    def __init__(self,H,b):
        A,D=H[:4,:4],H[4:,4:]
        u,v=b[:,:4],b[:,4:]
        self.ld=np.linalg.eigvalsh(D)[0]
        assert self.ld>0. and np.linalg.eigvalsh(A)[0]>0.
        z=v@np.linalg.inv(D)
        self.r=norm(z)
        self.rv=dot(v,z)
        self.free=self.rv+dot(u,u@np.linalg.inv(A))
        self.lower=np.full(len(u),-np.inf)
        self.sky=np.zeros_like(u)
        self.z=z
        self.branches=[]
        for F,G in [BASES,BASES[::-1]]:
            J=F.T@A@F
            Jinv=np.linalg.inv(J)
            f=(u@F)@Jinv
            gain=self.rv+dot(f,u@F)
            beta=(u-(f@F.T)@A)@G
            cond=np.linalg.norm(Jinv@(F.T@A@G),ord=2)
            self.branches.append((gain,norm(f),2.*norm(beta),np.linalg.eigvalsh(J)[0],cond))
            S=feasible(F,f,z)
            score=self.rv+dot(S,2.*u-S@A)
            keep=score>self.lower
            self.lower[keep]=score[keep]
            self.sky[keep]=S[keep]
        assert np.all(self.lower<=self.free+EPS)

    def possible(self,threshold):
        """Necessary conditions to reach a supplied gain. Applies separately to each draw."""
        T=np.asarray(threshold)-EPS
        room=self.free-T
        limit=self.r+np.sqrt(np.maximum(room,0.)/self.ld)
        possible=np.zeros(len(self.r),bool)
        for gain,r0,beta,lam,cn in self.branches:
            # u denotes an upper limit on the smaller circular component.
            u=limit/np.sqrt(2.)
            for _ in range(4):
                margin=gain+beta*u-T
                rem=np.maximum(0.,np.minimum(margin,room))
                R=self.r+np.sqrt(rem/self.ld)
                lo=r0-cn*u-np.sqrt(np.maximum(0.,margin)/lam)
                u=np.minimum(u,R/np.sqrt(2.))
                # If lo<=0, the product constraint gives no further restriction.
                u=np.minimum(u,np.where(lo>0.,R**2/(2.*np.maximum(lo,1.e-40)),np.inf))
            possible|=(gain+beta*u>=T)
        possible&=self.free>=T
        assert np.all((self.lower<T)|possible)
        return possible

def tests():
    """Independent geometric checks with randomly weighted feasible orbits."""
    from physical import nominal,angles
    from types import SimpleNamespace
    rng=np.random.default_rng(2420)
    for _ in range(15):
        H=np.zeros((6,6))
        for k,n in [(0,4),(4,2)]:
            L=rng.normal(size=(n+1,n))
            H[k:k+n,k:k+n]=L.T@L+.01*np.eye(n)
        B=rng.normal(size=(400,3,2))
        axes=np.linalg.qr(B)[0]*rng.uniform(0.,20.,size=(400,1,1))
        q=np.column_stack([axes[:,:2].transpose(0,2,1).reshape(-1,4),axes[:,2]])
        v=q@H+rng.normal(size=q.shape)
        true=dot(q,2.*v-q@H)
        fit=Bounds(H,v)
        assert np.all(fit.possible(true))
        assert np.all(fit.possible(fit.lower))
        for j in [1,3,10]:
            z=np.r_[fit.sky[j],fit.z[j,::-1]]
            par=angles(z,380.,0.,273.)
            w=nominal(SimpleNamespace(alpha=par['alpha_mas'],**par))
            np.testing.assert_allclose(z,w,atol=1.e-8)
    np.testing.assert_allclose(feasible(BASES[0],np.zeros((1,2)),np.zeros((1,2))),0.)

def run():
    tests()
    r=labels()['Tau Ceti']
    parts=realizations(prepare(r,0,'visits','base'))
    query="method=='median' and model=='visits' and variant=='base'"
    profile=out('tau_profile').query(query).sort_values('P')
    peak,=out('tau_peaks').query(query+" and window=='year'").itertuples()
    fixed,=profile.loc[np.isclose(profile.P,r.P,atol=1e-8,rtol=0)].itertuples()
    limits={'refined':peak.gain,'grid':profile.gain.max(),'K26':fixed.gain}
    size=N*len(MODES)
    upper={k:np.zeros(size,dtype=bool) for k in limits}
    high=np.full(size,-np.inf)
    periods=np.full(size,np.nan)
    checks=[]
    for i,row in enumerate(profile.itertuples()):
        H,b=statistics(row.P,parts,i%40==0)
        fit=Bounds(H,b)
        sky=fit.sky[0]
        physical=np.r_[sky,fit.z[0,::-1]]
        direct=sum(d.gain([row.P,0.,0.],physical) for d,*_ in parts)
        np.testing.assert_allclose(direct,fit.lower[0],atol=EPS,rtol=0.)
        assert fit.possible(row.gain)[0] and fit.lower[0]<=row.gain+EPS
        assert np.all(fit.possible(fit.lower))
        checks.append(dict(P=row.P,physical=row.gain,feasible=fit.lower[0],unrestricted=fit.free[0],
                           rv=fit.rv[0],direct=direct))
        lo=fit.lower[1:]
        better=lo>high
        periods[better]=row.P
        high[better]=lo[better]
        if row.P==fixed.P:forced=lo.copy()
        for k,T in limits.items():
            if k!='K26' or row.P==fixed.P:upper[k]|=fit.possible(T)[1:]
    save('joint_null_profile',checks,15)
    rows=[]
    casts=[]
    for i,mode in enumerate(MODES):
        sl=slice(i*N,(i+1)*N)
        trials=dict(mode=mode,draw=np.arange(1,N+1),best_feasible=high[sl],P=periods[sl],fixed_feasible=forced[sl])
        for k,T in limits.items():
            z=(forced if k=='K26' else high)[sl]
            yes=z>T+EPS
            maybe=upper[k][sl]
            assert (maybe|~yes).all()
            trials['possible_'+k]=maybe
            rows.append(dict(mode=mode,test=k,threshold=T,periods=1 if k=='K26' else len(profile),
                             draws=N,lower=yes.sum(),upper=maybe.sum(),unresolved=(maybe&~yes).sum(),
                             frac_lo=yes.mean(),frac_hi=maybe.mean()))
        casts.append(pd.DataFrame(trials))
    save('joint_null_trials',pd.concat(casts,ignore_index=True),15)
    print(save('joint_null',rows,15).to_string(index=False))
if __name__=='__main__':run()
