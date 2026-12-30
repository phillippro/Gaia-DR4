"""Two absolute positions with infrared and Gaia velocities.

Use one common nuisance posterior for the 0, A, B and A+B integrals.
Check against the original four independent posterior banks. A reflected
orbit has the same two sky coordinates but the opposite line of sight.
Keep that sign fixed across the two spectrographs.
"""
import sys,os,zlib
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from scipy.stats import qmc
from numpy.polynomial.legendre import leggauss
from select_list import P,S,rd,save
from itertools import product
ROOT=P/'sloan'
KEYS=('w11','w28','w32','lp465','futau')
J=1047.35;Y=365.25;KV=149597870.7/86400.;T=2.*np.pi
def read(k,a):
    return [r for r in rd(ROOT/('sdss_'+a+'.csv')) if r['key']==k]
def system(k):
    # Import exactly one wrapper per process. They extend the same paired
    # likelihood module with different data directories and structures.
    if k.startswith('w'):
        import orbit as o
        fit=o.Fit;case=o.primary[k];ll=o.ll;d='cold'
    elif k=='lp465':
        sys.path.insert(0,str(S/'extended'))
        import analysis as o
        fit=o.Fit;ll=o.ll;case=k;d='extended'
    else:
        assert k=='futau'
        sys.path.insert(0,str(S/'paired'))
        import likelihood as ll
        fit=ll.Likelihood;case=k;d='duals'
    galaxy=ll.GA[ll.SYSTEMS[k]['a_id']]
    return case,fit,galaxy,S/'outputs'/d
def exposure(p,t,width=None):
    # p = period in days, e, initial phase, reflex a in AU, cosine
    # of inclination, node, omega. Independent of the sky engine.
    P,e,w,a,h,node,om=p.T[:,:,None]
    u=a*np.sqrt((1.-h)*(1.+h))
    def get(x,rate):
        M=T*((x[None,:]/P+w+.5)%1.-.5)
        E=M+.85*np.copysign(e,M)
        for j in range(14):
            c=np.cos(E);s=np.sin(E)
            dx=(E-e*s-M)/(1.-e*c)
            if np.max(abs(dx))<5.e-13:break
            E-=dx
        assert np.max(abs(E-e*s-M))<1.e-10
        g=np.sqrt((1.-e)*(1.+e))
        if rate:return KV*u*(T/P)/(1.-e*c)*(-s*np.sin(om)+g*c*np.cos(om))
        return u*((c-e)*np.sin(om)+g*s*np.cos(om))
    if width is None:return get(t,True)
    return KV*(get(t+.5*width,False)-get(t-.5*width,False))/width
def both(x):
    return np.logaddexp(x[:,0],x[:,1])-np.log(2.)
def gaia(h,p):
    if len(h.rv)==0:return np.zeros((len(p),2))
    assert len(h.src)==1 and h.src[0]=='Gaia'
    t,y,e,d=h.rv.T
    assert np.all(d==0)
    G=exposure(p[:,14:21],t)
    W=1./(e**2+p[:,49,None]**2)
    def cost(x):
        m=(W*x).sum(1)/W.sum(1)
        return -.5*np.sum(W*(x-m[:,None])**2,axis=1)
    base=cost(y)
    return np.column_stack([cost(y-G)-base,cost(y+G)-base])
class Velocity:
    def __init__(self,k,cat):
        z=read(k,'field_cal');s=read(k,'external_scale')
        self.n=n=len(z);self.k=k
        assert len(s)==n and all(x['source_id']==cat['source_id']for x in z)
        a=lambda r:np.array([float(v[r])for v in z])
        b=lambda r:np.array([float(v[r])for v in s])
        self.t=a('tRC')-7.5*Y
        self.width=a('span')/86400.
        self.light=a('light')/86400.
        self.plates=a('plate')
        self.flags=int(sum(a('starflag')!=0))
        self.drift=2.298e-8*(float(cat['pmra'])**2+float(cat['pmdec'])**2)/float(cat['parallax'])
        self.acc=self.t/Y*self.drift
        self.y0=a('v')-self.acc
        self.y=a('v_cal')-self.acc
        self.e=a('error')
        self.zero=a('zero')
        assert max(abs(b('offset')-self.zero))<1.e-6 and max(abs(b('floor')-a('extra')))<1.e-6
        self.C=C=np.array([float(r['cov'])for r in read(k,'field_cov')]).reshape(n,n)
        assert max(abs(np.sqrt(np.diag(C))-a('night')))<1.e-9
        self.diag=0.;self.quad=0.;self.test=0.;self.peak=0.;self.nll=0.
        self.Xc=np.eye(n)[1:]-np.eye(n)[0]
        self.defs={}
        D=np.diag(self.e**2)
        W=C+D+np.diag(a('extra')**2)
        self.W=W
        self.defs['cal']=(self.y,W)
        self.defs['raw']=(self.y0,W)
        self.defs['catalog']=(self.y0,D)
        self.defs['night']=(self.y,C+D+np.diag(b('night')**2))
        self.defs['season']=(self.y,C+D+np.diag(b('correlated')**2)+np.outer(b('season'),b('season')))
        self.defs['wide']=(self.y,C+D+np.eye(n)*.25**2)
        # Independent masks and interpolation directions share pixels.
        # Use each solution once as an alternative to the DR17 velocities.
        a0=read(k,'line_shifts')
        for mask in ('main','width','clean','broad'):
            g=[x for x in a0 if x['mask']==mask]
            if len(g)!=n:continue
            assert [x['mjd']for x in g]==[x['mjd']for x in z]
            v=np.array([float(x['velocity'])for x in g])
            self.defs['pixel_'+mask]=(v-self.zero-self.acc,W)
        # The plate calibration absorbs changes common to the targets.
        # The next variant applies the independent correction *without*
        # subtracting a common plate term. It is a sensitivity check.
        self.defs['bary']=(self.y0+a('bc_delta'),W)
        if len(np.unique(self.plates))>1:
            H=[]
            for plate in np.unique(self.plates):
                M=np.eye(n)[self.plates==plate]
                H.extend(M[1:]-M[0])
            self.plateH=np.asarray(H)
        else:self.plateH=None
    def loglike(self,y,C,G,H=None,prove=False):
        if H is None:H=self.Xc
        x=H@y
        Q=H@C@H.T
        W=np.linalg.inv(Q)
        f=G@H.T
        f2=-.5*np.sum(f*(f@W),axis=1)
        f1=f@(W@x)
        z=np.column_stack([f2+f1,f2-f1])
        log0=-.5*(np.linalg.slogdet(Q)[1]+x@W@x)
        if prove:
            U=np.linalg.inv(C);u=np.ones(len(y));w=U@u
            R=U-np.outer(w,w)/(w.sum())
            ref=-.5*(np.linalg.slogdet(C)[1]+np.log(w.sum())+y@R@y)
            test=max(abs(ref-log0),np.max(abs(H.T@W@H-R)))
            for i,g in enumerate((G[:30],-G[:30])):
                e=y-g
                test=max(test,max(abs(z[:len(e),i]-.5*(y@R@y-np.sum(e*(e@R),axis=1)))))
            self.test=max(self.test,test)
            assert test<1.e-6,test
        return z,log0
    def free(self,G,m):
        u,w=leggauss(m)
        terms=[];nul=[]
        for a,b in zip(.003*(1./.003)**(.5*(u+1)),w):
            t,l=self.loglike(self.y,self.W+np.eye(self.n)*a*a,G)
            nul.append(l+np.log(b))
            terms.append(t+nul[-1])
        return logsumexp(terms,axis=0)-logsumexp(nul)
    def predict(self,p,all_tests=True):
        G=exposure(p,self.t,self.width)
        valid=np.unique(np.r_[np.arange(min(len(p),8)),np.argsort(p[:,0]*(1.-p[:,1])**1.5)[:12]])
        q,w=leggauss(18)
        x=exposure(p[valid],(self.t[:,None]+.5*q*self.width[:,None]).ravel()).reshape(len(valid),self.n,-1)
        self.quad=max(self.quad,np.max(abs(x@(.5*w)-G[valid])))
        assert self.quad<.000001
        m={}
        for label,(y,C)in self.defs.items():
            m[label]=self.loglike(y,C,G,prove=True)[0]
        if self.plateH is not None:
            m['separate']=self.loglike(self.y,self.W,G,self.plateH)[0]
        m['mid']=self.loglike(self.y,self.W,exposure(p,self.t))[0]
        m['duration']=self.loglike(self.y,self.W,exposure(p,self.t,self.light))[0]
        m['free']=self.free(G,32)
        which=np.argsort(np.max(m['free'],axis=1))[-160:]
        self.diag=max(self.diag,np.max(abs(self.free(G[which],55)-m['free'][which])))
        self.peak=max(self.peak,float(abs(G).max()))
        return m,np.ptp(G,axis=1)
    def checks(self):
        return dict(quad=self.quad,offset=self.test,jitter=self.diag,velocity=self.peak,nIR=self.n,flags=self.flags,
                    secular=self.drift,elapsed=np.ptp(self.t),duration=max(self.width))
def loadbank(folder,case,j,r):
    with np.load(folder/(case+'_'+str(j)+'_'+str(r)+'.npz'))as d:
        return {k:d[k]for k in ('U','w','ll','p','meta','logz','seed')}
def direct(h,p,j):
    h.u[:]=p
    return h.engine.ps_eval(h.ptr,h.up,j,h.op)
def validate(hs,folder,case,rep,ap):
    out=[]
    for j,h in enumerate(hs):
        d=loadbank(folder,case,j,rep)
        f=np.argsort(d['w'])[-8:];u=d['U'][f]
        r=np.array([h(t)for t in u]);e=max(abs(d['ll'][f]-r))
        assert e<2.e-6,(case,j,e)
        if j&1:
            pp=d['p']
            v=gaia(h,pp)
            m,span=ap.predict(pp[:,14:21])
            for i in f:
                p=pp[i].copy()
                l=direct(h,p,j);before=h.o[9]
                p[[19,20]]+=np.pi
                after=direct(h,p,j);neg=h.o[9]
                direct(h,p,0);zero=h.o[9]
                err=max(abs(v[i,0]-before+zero),abs(v[i,1]-neg+zero),abs(l-after-before+neg))
                e=max(e,err)
                assert e<2.e-6,(case,j,e)
            lw=np.log(d['w'])
            for case1,vals in m.items():
                # Existing posterior includes the observed node sign.
                # Rao-Blackwellize over the two signs conditional on the sky.
                x=both(v+vals)-both(v)
                stats={}
                for typ,q0 in [('signed',vals[:,0]),('both',x)]:
                    ll=logsumexp(lw+q0)
                    t=np.exp(lw+q0-ll)
                    stats[typ]=ll;stats[typ+'_ess']=1./(t@t);stats[typ+'_max']=max(t)
                out.append(dict(case=case,model=j,rep=rep,kind=case1,n=len(span),err=e,
                     span=d['w']@span,**stats))
    return out

def wr(f,g):
    save(f,g,list(dict.fromkeys(k for r in g for k in r)))
def run(tag,k,rep,power):
    case,fit,cat,folder=system(k)
    dest=P/'windows'/tag;dest.mkdir(exist_ok=True,parents=True)
    stem=k+'_'+str(rep)+'.csv'
    seed=zlib.crc32((tag+stem).encode())
    h0,h1,h2,h=[fit(case,j)for j in range(4)]
    assert not h.close and h.law==0 and h.dim==h0.dim+14 and h.meta[9]==0.
    ap=Velocity(k,cat)
    if rep<2:
        out=validate([h0,h1,h2,h],folder,case,rep,ap)
        wr(dest/('bank_'+stem),out)
    d=loadbank(folder,case,0,rep%2)
    N=2**power
    q=qmc.Sobol(15,seed=seed).random_base2(power)
    idx=np.searchsorted(np.cumsum(d['w']),q[:,14])
    log0=d['ll'][idx]
    u=np.column_stack([d['U'][idx],q[:,:14]])
    p=np.array([h.vector(a).copy()for a in u])
    assert np.allclose(p[:,4:6],d['p'][idx,4:6],rtol=1.e-12)
    # The native period and mass law is the one in each earlier run.
    masses=h.meta[2:4]*J
    a,b=masses
    assert h.period==(10.,300.) and not h.close
    native=[(v/m**(1./3.)*M,v*np.exp(w)/m**(1./3.)*M)for (_,v,w),m,M in zip(h.bound,h.meta[2:4],masses)]
    nA=sum(h.data[:h.ng,7]==0);nB=h.ng-nA
    common=dict(tag=tag,key=k,case=case,rep=rep,chain=rep%2,seed=seed,n=N,A_epochs=nA,B_epochs=nB,
        pairs=int(h.data[:h.ng,9].sum()),images=h.ni//2,nrv=len(h.rv),mass_A=a,mass_B=b,
        min_A=native[0][0],max_A=native[0][1],min_B=native[1][0],max_B=native[1][1])
    # Validate sky position changes against a matrix inversion reference
    # using the actual Gaia windows, imaging and velocity masks.
    print('inputs',common,flush=True)
    outputs=[];diag=[];bands=[];stats=[];comps=[]
    for mode in ('native','twin','giant'):
        v=p.copy()
        if mode=='twin':
            # Equal angular displacements with opposite signs. The same
            # signal appears in B minus A for every orbit and at any date.
            lo=max(native[0][0]/a**(2./3.),native[1][0]/b**(2./3.))
            hi=min(native[0][1]/a**(2./3.),native[1][1]/b**(2./3.))
            assert hi>lo
            s=lo*(hi/lo)**q[:,3]
            v[:,17]=(v[:,14]/Y)**(2./3.)*s/J**(1./3.)
            v[:,21:28]=v[:,14:21];v[:,26]+=np.pi
        if mode=='giant':
            for pos,M,x in [(14,a,q[:,3]),(21,b,q[:,10])]:
                top=min(.26*M,13.)
                if pos==14:top=min(.10*M,13.)
                mp=top**x
                assert top>1.
                v[:,pos+3]=(v[:,pos]/Y)**(2./3.)*mp/M**(2./3.)/J**(1./3.)
        q0=(v[:,14]/Y)**(2./3.);q1=(v[:,21]/Y)**(2./3.)
        mA=v[:,17]/q0*J**(1./3.)*a**(2./3.)
        mB=v[:,24]/q1*J**(1./3.)*b**(2./3.)
        # Short arcs assume total host-system masses remain fixed.
        # Retain the original domain for reproduction, and separately
        # require clearance of three Jupiter radii at B and two stars at A.
        periA=q0*(a/J)**(1./3.)*(1.-v[:,15])
        periB=q1*(b/J)**(1./3.)*(1.-v[:,22])
        safe=(periB>=3.*.0004779)&(periA>=max(.0014337,2.*.0046505*(a/J)**.8))&(mA<=13.)&(mB<.5*b)
        if mode=='twin':
            assert min(mB)>=native[1][0]-1.e-9 and max(mB)<=native[1][1]+1.e-9
            assert min(mA)>=native[0][0]-1.e-9 and max(mA)<=native[0][1]+1.e-9
            assert np.max(abs(mA/mB-(a/b)**(2./3.)))<1.e-8
        members=['A','B'] if mode=='twin'else ['A','B','both']
        diff=0.;rvdiff=0.;geom=0.;sc={}
        V=gaia(h,v)
        # At fixed nuisance parameters remove the reference stellar
        # RV term once. With a planet add back both signs after combining.
        scores={}
        for j,label in enumerate(members,1):
            data=np.fromiter((direct(h,z,j)for z in v),dtype=np.float64,count=N)
            scores[label]=data-log0-(V[:,0]if j&1 else 0.)
            assert np.isfinite(scores[label]).all()
            for i in np.unique(np.r_[np.arange(6),np.argsort(scores[label])[-8:]]):
                z=v[i].copy()
                x=direct(h,z,j);obs=h.o[9]
                assert x>-1.e80 and abs(h.o[6]-(mA[i]if j&1 else 0.))<1.e-5
                assert abs(h.o[7]-(mB[i]if j&2 else 0.))<1.e-5
                z[[19,20]]+=np.pi
                y=direct(h,z,j);rev=h.o[9]
                w=direct(h,z,0);null=h.o[9]
                diff=max(diff,abs(w-log0[i]),abs(x-obs-y+rev))
                if j&1:rvdiff=max(rvdiff,abs(V[i,0]-obs+null),abs(V[i,1]-rev+null))
                if mode=='twin':
                    def sky(A):
                        a,b,c,d=np.cos(A[5]),np.sin(A[5]),np.cos(A[6]),np.sin(A[6])
                        return A[3]*np.array([a*c-b*A[4]*d,-a*d-b*A[4]*c,b*c+a*A[4]*d,-b*d+a*A[4]*c])
                    geom=max(geom,max(abs(sky(z[14:21])+sky(z[21:28]))))
        assert max(diff,rvdiff)<2.e-6 and geom<1.e-10,(k,diff,rvdiff,geom)
        apv,span=ap.predict(v[:,14:21])
        pred={k:both(V+t)for k,t in apv.items()}
        pred.update(astro=np.zeros(N),gaia=both(V),without_RVS=both(apv['cal']),detached=both(V)+both(apv['cal']))
        lab=dict(**common,mode=mode)
        diag.append(dict(**lab,**ap.checks(),baseline=diff,Gaia_check=rvdiff,geometry=geom,clear=sum(safe),
                    peak=max(np.max(x) for x in scores.values())))
        for cut,sel in [('full',np.ones(N,bool)),('clear',safe)]:
            if not sel.any():continue
            for m,G in pred.items():
                y=dict(**lab,support=cut,method=m,used=int(sel.sum()))
                for label,X in scores.items():
                    z=X+(0. if label=='B'else G)
                    idx0=sel
                    ll=logsumexp(z[idx0])
                    w=np.exp(z[idx0]-ll)
                    y[label]=ll-np.log(len(w))
                    y[label+'_ess']=1./(w@w);y[label+'_peak']=max(w)
                    if label!='B':
                        y[label+'_span']=w@span[idx0]
                        y[label+'_mA']=w@mA[idx0]
                        y[label+'_below']=w@(span[idx0]<.3)
                    if label!='A':y[label+'_mB']=w@mB[idx0]
                    if m in ('gaia','cal','night','season','pixel_width','free')and cut=='clear':
                        val=mB if label=='B'else mA
                        for side,per in [('fast',(v[:,21]if label=='B'else v[:,14])<30.),
                                        ('slow',(v[:,21]if label=='B'else v[:,14])>=100.),
                                        ('sub',val<1.),('super',val>=1.),('heavy',val>=5.)]:
                            band=sel&per
                            n=int(band.sum())
                            if n<10:continue
                            t=logsumexp(z[band]);r=np.exp(z[band]-t)
                            bands.append(dict(**lab,method=m,signal=label,bin=side,used=n,ln=t-np.log(n),
                                prior=n/int(sel.sum()),fraction=np.exp(t-ll),ess=1./(r@r),peak=max(r)))
                outputs.append(y)
        print('tested',mode,diff,rvdiff,geom,ap.checks(),flush=True)
    for f,arr in [('terms',outputs),('checks',diag),('mass',bands)]:
        wr(dest/(f+'_'+stem),arr)
if __name__=='__main__':
    tag,power=sys.argv[1:3]
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    rep,pos=divmod(i,len(KEYS))
    run(tag,KEYS[pos],rep,int(power))
