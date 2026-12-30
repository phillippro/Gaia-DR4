"""Refit line-dependent velocities on the original pixels.
Doppler shifts translate both the deformed spectrum and its line classes.
Local shape and observer-frame terms are simultaneous nuisance variables.
"""
from pathlib import Path
import sys,time
import numpy as np
from scipy import sparse
import color_motion as cm
import line_colors as lc
from profile_segments import bg,operator,mat
import nonlinear as nl
import observer as obs
from profile_merge import inverse,symmetric
OUT=lc.OUT/'refit'
# Original nonlinear treatment, observer residual model, whether
# line width and skew are also functions of the three scores, omitted h.
FITS=dict(fit=('nl5','',0,()),observer=('nl5','obsFull',0,()),
     broad=('nl5','obsFree',0,()),tight=('nlCut','',0,()),more=('nl5','',1,()),
     earth=('nl5','obsFull',1,()),cut=('nlCut','',1,()),independent=('nl5','',0,(0,1,2)),
     short=('nl5','',0,(0,1,2,3,4,5,7,8)),long=('nl5','',0,(10,13,14,16,17,19,20)),
     kernel=('nl35','',0,()),fine=('nlFine','',0,()),zero=('nl5','',0,()),
     lowweight=('nlTight','',0,()),wide=('nlWeak','',0,()),
     fixed=('nl5','obsFixed',0,()),water=('nl5','obsWater',0,()),detector=('nl5','obsDet',0,()),
     reverse=('nl5','obsPlacebo',0,()),exclude2=('nl5','',1,(2,)))
for key,(base,earth,shape,omit)in FITS.items():
    nl.LABEL[key]=nl.LABEL[base]
class Color(nl.Segment):
    def __init__(self,h,label):
        self.label=label;self.earth=FITS[label][1];self.more=FITS[label][2]
        if self.earth:
            obs.Observer.__init__(self,h,self.earth)
            self.label=label
        else:
            nl.Segment.__init__(self,h,label)
            self.nstar=len(self.c)
        self.k=13 if self.more else 7
        j=self.ix;n=self.n
        self.jmat=np.c_[j[:,None]+n*np.arange(self.k),n*self.k+j[:,None]*6+np.arange(6)]
        g,origin=lc.pixels(h,nl.LABEL[label][4],return_origin=True)
        assert np.ptp(self.X-g[-1][:,1])<1.e-8
        self.abs0=origin-(self.X-g[-1][:,1])[0]
        v=float(bg.read(lc.OUT/f'check_{h:02d}.csv')[0]['registration'])
        u=self.abs0+self.X-self.ref[j]
        self.labels,_=lc.make_labels(u,v,'base')
    def solve_templates(self,G,Y):
        if self.earth:return obs.Observer.solve_templates(self,G,Y)
        return nl.Segment.solve_templates(self,G,Y)
    def design(self,u,c,p,deriv=True):
        j=self.ix;n=self.n;d=self.d;nc=self.nstar
        x=self.X-u[:n][j]
        t=p.reshape(n,6);amp=1.+t[j,0]
        if np.min(amp)<.1:return None
        A=u.reshape(self.k,n).T[j]
        # The scores move with the common spectrum. Their gradients
        # contribute to the derivative with respect to the shift.
        X=x+self.abs0;L=self.labels(X)
        mix=lambda a,b:np.einsum('ij,ij->i',a,b)
        if not np.isfinite(L).all():return None
        z=x-mix(L[:,:3],A[:,1:4])
        e=A[:,5].copy();o=A[:,6].copy()
        if self.more:
            e+=mix(L[:,:3],A[:,7::2]);o+=mix(L[:,:3],A[:,8::2])
        weights=np.column_stack([1.-e/d,(e+o)/(2.*d),(e-o)/(2.*d),-o/(4.*d),o/(4.*d)])
        ivals=[];basis=[];slope=[];flux=[]
        for i,delta in enumerate((0.,-d,d,-2.*d,2.*d)):
            ix,B,V=operator(z+delta,self.step,nc)
            flux.append(mix(B,c[ix]))
            if deriv:
                ivals.append(ix);basis.append(B*(amp*weights[:,i])[:,None])
                slope.append(-mix(V,c[ix]))
        a=sum(f*weights[:,i]for i,f in enumerate(flux))+L[:,3]*A[:,4]
        pred=amp*a+mix(self.Z,t[j,1:])
        if self.earth:pred+=self.aux@c[nc:]
        if not deriv:return pred
        vel=amp*sum(g*weights[:,i]for i,g in enumerate(slope))
        r,m,t0,w,s=flux
        ev=amp*(m+t0-2.*r)/(2.*d);od=amp*((m-t0)/(2.*d)-(w-s)/(4.*d))
        C=self.labels(X,1)
        d0=vel*(1.-mix(C[:,:3],A[:,1:4]))-amp*C[:,3]*A[:,4]
        if self.more:
            d0-=ev*mix(C[:,:3],A[:,7::2])+od*mix(C[:,:3],A[:,8::2])
        jac=[d0,vel[:,None]*L[:,:3],amp*L[:,3],ev,od]
        if self.more:jac+=[f*L[:,k] for k in range(3) for f in (ev,od)]
        S=mat(np.hstack(ivals),np.hstack(basis),nc)
        S.sum_duplicates();S.eliminate_zeros()
        if self.earth:S=sparse.hstack([S,self.aux],format='csr')
        D=mat(self.jmat,np.column_stack(jac+[a,self.Z]),(self.k+6)*n)
        return pred,S,D
# Multiple inheritance supplies Observer's initialization and its
# calibrated nuisance design. Its default spectral model is not used.
class EarthColor(Color,obs.Observer):pass
def validate(label,h):
    cls=EarthColor if FITS[label][1] else Color
    a=cls(h,label);n=a.n;k=a.k
    u=np.r_[a.ref,np.zeros(n*(k-1))]
    np.testing.assert_allclose(a.data-a.design(u,a.c,a.p,False),a.initial,atol=2.e-10)
    V,b=a.linearize(u,True)
    err=None
    if label in ('fit','more'):
        folder=lc.OUT/'flex' if a.more else lc.OUT
        name='flex' if a.more else 'base'
        with np.load(folder/f'{name}_{h:02d}.npz') as z:
            W=np.kron(np.eye(k),a.Q)
            err=abs(W@V@W.T-z['info'][:len(W),:len(W)]).max()
            assert err<.0001,err
    rng=np.random.default_rng(271740+h)
    u+=rng.normal(0.,.070,len(u))
    if a.earth:a.c[a.nstar:]=rng.normal(0.,.001,len(a.c)-a.nstar)
    a.linearize(u,True)
    return dict(test=label,h=h,dates=n,pixels=len(a.ix),columns=k,identity=err,
          derivative=a.derivative_error,loss=a.loss_error)
def fit(label):
    OUT.mkdir(exist_ok=True,parents=True)
    tic=time.time()
    base,earth,more,omit=FITS[label]
    f=nl.Fit(label,segment=EarthColor if earth else Color,tight=base=='nlCut',omit=omit)
    n=f.u;k=f.k
    d=n*k;lin=f.lin[:d].reshape(k,n)
    lin[5:]=1./f.sd**2
    if label!='zero':
        with np.load(lc.H/'fit_d50_s075.npz')as z:
            f.p[:n]=z['v'][:n];f.p[5*n:7*n]=z['v'][n:]
    f.trace=[];converged=False
    for i in range(170):
        if f.iterate(i):converged=True;break
        r=f.trace[-1]
        if r['max_du']<.00002 and abs(r['delta'])<.00002 and r['max_cal']<.0001:
            f.p-=f.du*r['gain']
            break
    else:raise ValueError(f.trace[-1])
    T=f.prec;A=T[:d,d:]@inverse(T[d:,d:])
    P=symmetric(T[:d,:d]-A@T[d:,:d])
    V=inverse(P);w=f.p[:d]+f.du[:d]
    assert abs(w-f.p[:d]-V@(f.score[:d]-A@f.score[d:])).max()<1.e-6
    # Undo the shape prior locally before forming the unrestricted
    # thermal contrasts. This keeps the velocity nuisance unregularized.
    M=P-np.diag(lin.ravel())
    C=inverse(M);v=C@(P@w)
    err=abs(C@M-np.eye(d)).max()
    assert err<.00001
    np.savez_compressed(OUT/f'fit_{label}.npz',T=f.dates,Q=f.Q,time=f.time,v=w,C=V,raw=v,rawC=C,penalty=lin)
    rows=[]
    for stage,xx,Y in [('raw',v,C),('regularized',w,V)]:
        j=n*7
        # Preserve only the required marginal coordinates, retaining all
        # covariances with the additional terms in the inversion above.
        g=np.repeat(cm.UNITS,n)
        z=dict(t=f.time,T=f.dates,Q=f.Q,y=xx[:j]*g,C=(Y[:j,:j]*g)*g[:,None],
              cols=list(range(7)),identity=err,resp=np.zeros((j,j)))
        for keep in ('full','no_low','no1','no2','no3','shared'):
            a=cm.analyze(z,keep)
            a={k:v for k,v in a.items() if '_leak' not in k and not k.endswith('_gain')}
            rows.append(dict(name=label,stage=stage,observer=earth,shape=more,k=k,nseg=len(f.parts),
                        pixels=f.trace[-1]['pixels'],omit='|'.join(map(str,omit)),hard=int(converged),
                        steps=len(f.trace),delta=f.trace[-1]['delta'],max_step=f.trace[-1]['max_du'],
                        seconds=time.time()-tic,**a))
    bg.save(OUT/f'motion_{label}.csv',rows);bg.save(OUT/f'trace_{label}.csv',f.trace)
    print(label,rows[0],flush=True)
if __name__=='__main__':
    j=int(sys.argv[1])
    if sys.argv[2]=='check':
        OUT.mkdir(parents=True,exist_ok=True)
        rows=[]
        for key in ('fit','more','observer','earth','tight'):
            r=validate(key,[1,8,20][j]);print(r,flush=True);rows.append(r)
        bg.save(OUT/f'check_{j}.csv',rows)
    else:fit(sys.argv[2].split(',')[j])

