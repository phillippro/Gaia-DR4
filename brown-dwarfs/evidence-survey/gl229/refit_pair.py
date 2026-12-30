"""Refit Gl 229 directly with proposals for incomplete velocity data.

At each sampled outer state and phase geometry the normalized proposal
for f,J mixes the full likelihood with four likelihoods that keep all
Ba-Bb contrasts but discard specified common velocities. Reintegrate
the interacting system after drawing f. Apply the exact inverse of
the mixed conditional density, including the log-jitter quadrature.
The reference and endpoint normalizations are used only to check the
weights. New paths and outputs are isolated from the earlier analysis.
"""
import os
os.environ.update(GJ_PHASES='all',GJ_CLOCK='bary',BD_LINKS='more',BD_GL_PROPOSAL='1')
import project_pair as pp
from project_pair import bp,hist,a,cm,priors,phase_orbit,np,logsumexp,sys
from scipy.special import ndtri
from numpy.polynomial.legendre import leggauss
from unittest.mock import patch
from pathlib import Path
import mass_gap as gap
import outer_smc as osmc

ROOT=bp.D.parent/'outputs'/'rvfactors'
BASE=bp.D/'direct'
Simple=bp.Pair
# Law, excluded common components, proposal probability.
MODES=[(0.,'',.18),(300.,'',.18),(0.,'01',.11),(0.,'34',.16),
       (0.,'56',.11),(300.,'34',.09),(0.,'0123456',.17)]
class Factor(Simple):
    def __init__(self,sd,drop,nodes):
        super().__init__(sd,nodes)
        self.drop=drop
        self.only=len(drop)==7
        if not drop:return
        # Matrix acting on raw velocities, with one row for each difference
        # and one for Ba on every date whose common signal is retained.
        I=np.eye(14)
        U=np.array([I[2*i+1]-I[2*i] for i in range(7)]+[I[2*i] for i in range(7) if str(i) not in drop])
        f=U@np.ones(14)
        for l,j in enumerate(self.jitter):
            C=np.diag(cm.rv_e.ravel()**2+j**2)+np.kron(np.eye(7),np.full((2,2),sd**2))
            V=U@C@U.T
            w=np.linalg.inv(V);ld=np.linalg.slogdet(V)[1]
            if not self.only:
                v=w@f;d=v@f;assert d>0.
                w-=np.outer(v,v)/d;ld+=np.log(d)
            self.M[l]=U.T@w@U;self.ld[l]=-.5*ld
    def solve(self,v,g):
        if not self.only:return super().solve(v,g)
        d=(cm.rv_y[:,1]-cm.rv_y[:,0])[None,:]-v
        s=(cm.rv_e**2).sum(1)[None,:]+2.*self.jitter[:,None]**2
        p=self.logw[:,None]-.5*(np.log(s).sum(1)[:,None]+(1./s)@(d*d).T)
        return logsumexp(p,axis=0),p,None,None,None,None
    def terms(self,v,g,f,j):
        x=np.zeros((len(f),11));x[:,7]=f;x[:,10]=j
        d,y,r=pp.components(x,v,g)
        if self.only:return d.sum(1)
        take=[i for i in range(7) if str(i) not in self.drop]
        var=r[:,take]+self.shared**2;w=1./var;h=w.sum(1)
        z=y[:,take]
        center=(w*z).sum(1)/h
        return d.sum(1)-.5*((w*(z-center[:,None])**2+np.log(var)).sum(1)+np.log(h))
    def check(self,v,g,f):
        Z,p,*_=self.solve(v,g)
        l=len(f)
        for j in range(len(self.jitter)):
            t=self.jitter[j]
            u=(cm.rv_y[None]-g[:,:,None]-v[:,:,None]*(np.array([0.,1.])-f[:,None,None])).reshape(l,14)
            L=self.ld[j]-.5*(u*(u@self.M[j])).sum(1)
            np.testing.assert_allclose(L,self.terms(v,g,f,np.full(l,t)),atol=4.e-9,rtol=2.e-10)
        h,w=leggauss(160)
        mat=np.array([self.terms(v,g,np.full(l,.45+.15*k),np.full(l,self.jitter[1])) for k in h])
        np.testing.assert_allclose(logsumexp(mat+np.log(.5*w[:,None]),axis=0),p[1]-self.logw[1],atol=5.e-8,rtol=1.e-10)
class Mix(Simple):
    def __init__(self,shared=0.,nodes=22,mask=None):
        super().__init__(shared,nodes,mask)
        assert mask is None and shared in (0,300)
        self.parts=[Factor(sd,k,nodes) for sd,k,_ in MODES]
        self.w=np.array([w for sd,k,w in MODES])
        np.testing.assert_allclose(self.w.sum(),1.)
        self.end=int(shared==300.)
    def batch(self,v,g,rng):
        n=len(v)
        choose=rng.choice(len(MODES),size=n,p=self.w)
        j=np.empty(n);x=np.empty(n);Z=[]
        for h,k in enumerate(self.parts):
            z,p,f,s,u,norm=k.solve(v,g);Z.append(z)
            idx=np.flatnonzero(choose==h);l=len(idx)
            if not l:continue
            cw=np.cumsum(np.exp(p[:,idx]-z[idx]),axis=0)
            np.testing.assert_allclose(cw[-1],np.ones(l),atol=1.e-9)
            b=np.minimum(len(p)-1,np.sum(rng.random(l)[None]>cw,axis=0))
            j[idx]=k.jitter[b]
            if k.only:x[idx]=.30+.30*rng.random(l)
            else:
                r=u[b,idx]+rng.random(l)*norm[b,idx]
                x[idx]=f[b,idx]+s[b,idx]*ndtri(np.clip(r,1.e-14,1.-1.e-14))
        assert ((.3<=x)&(x<=.6)).all()
        LL=np.array([k.terms(v,g,x,j) for k in self.parts])
        # The bridge subtracts the endpoint log-likelihood at this
        # provisional (pre-integration) velocity. Supply exactly that
        # value minus the actual conditional proposal density / prior.
        Q=logsumexp(np.log(self.w[:,None])+LL-np.asarray(Z),axis=0)
        return np.stack((LL[self.end]-Q,x,j))
    def sample(self,vel,g,rng):
        return np.concatenate([self.batch(vel[i:i+480],g[i:i+480],rng) for i in range(0,len(vel),480)],axis=1)

def check():
    bp.exact()
    rng=np.random.default_rng(152307)
    v=bp.orbit(bp.ref,bp.tr)[None,:,2]+rng.normal(0.,300.,(6,7))
    g=rng.normal(0.,150.,v.shape)
    for s in (0.,300.):
        m=Mix(s)
        for q in m.parts:q.check(v,g,np.linspace(.38,.49,len(v)))
        n=14000;u=np.repeat(v[:1],n,axis=0);h=np.repeat(g[:1],n,axis=0)
        ll,f,j=m.sample(u,h,rng)
        ref=m.parts[m.end].terms(u,h,f,j)
        for k in m.parts:
            r=k.terms(u,h,f,j)+ll-ref-k.solve(v[:1],g[:1])[0][0]
            w=np.exp(r)
            assert abs(w.mean()-1.)<.04 and max(w)<11.2
            print('normalization',s,k.shared,k.drop,round(w.mean(),6),round(w.std()/np.sqrt(n),6))

def setup(key,it):
    work=ROOT/(key+'_'+str(it));work.mkdir(parents=True,exist_ok=True)
    BASE.mkdir(exist_ok=True)
    bp.saved=hist.saved=cm.saved=work
    phase_orbit.R=bp.R=hist.R=cm.R=work
def draw(key,m,r,it,n,count,tag):
    setup(key,it)
    with patch.object(bp,'Pair',Mix):
        if key=='triple':
            for lab in ('base','shared'):
                with patch.object(a,'original_stage',osmc.firststage(tag,count)):
                    osmc.gg.sample(lab,m,r,it,n*count,1,1,False)
        else:
            if key=='gap':gap.activate(m,r)
            else:
                assert key=='null';a.configure(m,r,0)
            for lab in ('base','shared'):
                bp.run(lab,m,r,0,it,n*count,8)
                hist.analyses(hist.name(lab,m,r,0,it))
def summarize(key,m,r,it):
    setup(key,it);bp.exact()
    H,Z=cm.group(None,'base',m,r,int(key=='triple'),it)
    x,v,g,idx=map(H.get,['x','v','cm','sel'])
    zero=cm.velocity(x,v,g,0.);sh=cm.velocity(x,v,g,300.)
    src=np.where(H['origin']==1,sh,zero)
    # Each endpoint is an unbiased path for EVERY tested likelihood.
    # Combine symmetrically, without using the velocity to select paths.
    core=H['base']-src-np.log(2.)
    if key=='gap':
        p=priors(1.-x[:,6]/H['total'])
        use=p['positive']>0.
        core[~use]=-np.inf
        core[use]+=np.log(p['positive'][use]/p['flexible'][use])
    d,y,w=pp.components(x,v,g)
    groups={k:list(map(int,k)) for k in [*map(str,range(7)),'01','34','56']}
    rows=[]
    def write(kind,tag,label,L):
        total=core+L
        ln=logsumexp(total);p=np.exp(total-ln)
        ww=np.bincount(idx,weights=p)
        E=np.array([logsumexp(total[H['origin']==i])+np.log(2.) for i in [0,1]])
        assert abs(logsumexp(E)-np.log(2.)-ln)<2.e-8
        row=dict(key=key,m=m,rep=r,it=it,noise=label,kind=kind,group=tag,baseZ=Z,
            ln=ln,ess=1./(p@p),ess_outer=1./(ww@ww),maximum=max(p),top=max(ww),
            origin300=p@H['origin'],end0=E[0],end300=E[1])
        if kind=='all':
            for z,t in [(0,zero),(1,sh)]:
                if label==('shared300' if z else 'shared0'):
                    np.testing.assert_allclose(L,t,atol=5.e-7)
                    np.testing.assert_allclose(E[z],logsumexp(H['base'][H['origin']==z]),atol=2.e-8,rtol=1.e-10) if key!='gap' else None
        rows.append(row)
    for s in (0,75,100,150,200,250,300,400,500,600,800,1000,1500):
        for kind,tag,L in pp.project(d,y,w,s,groups):write(kind,tag,'shared%d'%s,L)
    t,wq=leggauss(36);t=(t+1.)*1200.;lw=np.log(wq)-.5*(t/300.)**2
    lw-=logsumexp(lw);I={}
    for s,h in zip(t,lw):
        for kind,tag,L in pp.project(d,y,w,s,groups):
            a1=kind,tag
            if a1 not in I:I[a1]=L+h
            else:I[a1]=np.logaddexp(I[a1],L+h)
    for (kind,tag),v in I.items():write(kind,tag,'half300',v)
    assert len(rows)==308
    phase_orbit.R=BASE
    phase_orbit.write('refit_%s_%d_%d_%d'%(key,m,r,it),rows)
    print('done',key,m,r,it,len(rows),flush=True)

if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:
        i=int(os.environ['SLURM_ARRAY_TASK_ID'])
        cmd,keys,it,n,count,tag=sys.argv[1:]
        j,k=divmod(i,len(keys.split(',')));r,m=divmod(j,2)
        key=keys.split(',')[k]
        if cmd=='run':draw(key,m,r,int(it),int(n),int(count),tag)
        summarize(key,m,r,int(it))

