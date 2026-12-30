"""Velocity, line shape, and residual spectra at rest at the observatory.

Fit the same pixels and calibration terms as nonlinear.py. Retain a cubic
B-spline observer spectrum, using actual wavelength or detector position.
The second wavelength template scales with the water proxy. Every weight,
derivative and template covariance enters the simultaneous fit. No orbital
period is used or passed to the spectral solver.
"""
import nonlinear as nl
from nonlinear import *
from disjoint import prepare as obs_prepare
SPECS={
    # Independent normal prior SD in relative continuum flux per spline knot.
    'obsFixed':(.014,0.,0.),
    'obsWater':(.014,.014,0.),
    'obsDet':(0.,0.,.014),
    'obsFull':(.014,.014,.010),
    'obsTight':(.004,.004,.003),
    'obsFree':(.040,.040,.025),
    'obsRigid':(.014,.014,.010),
    'obsPlacebo':(.014,0.,0.)}
for key in SPECS:LABEL[key]=LABEL['nl0' if key=='obsRigid' else 'nl5']
def coordinates(h,dates,ix,X):
    # Return the velocity offset used in the original barycentric reduction,
    # and the integer indices of precisely the same good detector pixels.
    with np.load(F/f'pixels_{h:02d}.npz') as f:
        take=[int(np.flatnonzero(f['ix']==i)[0]) for i in dates]
        vt=f['berv'][take];x=f['x'][take].astype(float);dat=f['data'][take].astype(float)
        lam=f['wl']*np.exp(x/C)
    corr=C*np.log1p(vt/C)
    assert np.max(abs(corr))<45. and np.ptp(corr)>2.
    pix=[];scale=np.median(np.diff(x,axis=1))
    offsets=[]
    for i in range(len(vt)):
        pos,_,w=obs_prepare(np.vstack([lam[i],dat[i]]),vt[i],.90)
        k=np.flatnonzero(w>0);k=k[(k>=10)&(k<len(pos)-10)]
        rel=ix==i
        assert rel.sum()==len(k)
        offsets.extend(pos[k]-X[rel])
        pix.append(k)
    assert np.ptp(offsets)<1.e-7
    return corr,np.concatenate(pix).astype(float)*scale
def factor(G,permutation):
    # Order the two or more spectral frames by approximate observed wavelength.
    # The finite data velocity span bounds the nonzero band width.
    z=G[permutation][:,permutation].tocoo()
    use=z.row>=z.col
    delta=z.row[use]-z.col[use];ix=z.col[use]
    width=max(delta)
    assert width<600,width
    A=np.zeros((width+1,z.shape[0]));A[delta,ix]=z.data[use]
    return cholesky_banded(A,lower=True,check_finite=False)
class Observer(Segment):
    def __init__(self,h,label):
        super().__init__(h,label)
        self.label=label
        self.nstar=len(self.c);self.nuis=[];self.base=0.
        self.order=np.arange(len(self.c))*self.step
        corr,det=coordinates(h,self.t,self.ix,self.X)
        self.corr=corr
        top=self.X-corr[self.ix]
        if label=='obsPlacebo':top=self.X+corr[self.ix]
        water=np.array([float(r['water']) for r in bg.read(D/'epochs.csv')])[self.t]
        assert np.isfinite(water).all()
        water=np.clip(water/np.median(water),.1,4.)-1.
        assert np.isfinite(water).all()
        self.series=[]
        for name,x,amplitude,dv,sd in zip(['observer','water','detector'],[top,top,det],
                       [np.ones(len(top)),water[self.ix],np.ones(len(det))],[2.2,2.2,1.4],SPECS[label]):
            if not sd:continue
            a=x.min()-4*dv
            nk=int(np.ceil((x.max()-a)/dv))+5
            i,b,v=operator(x-a,dv,nk)
            self.nuis.append(mat(i,b*amplitude[:,None],nk))
            self.series.append((name,len(self.c),nk,sd))
            # A smooth common spectrum in a different frame. Independent
            # proper coefficients give finite support over uncovered wavelengths.
            self.penalty=sparse.block_diag([self.penalty,sparse.eye(nk)/sd**2],format='csr')
            self.c=np.r_[self.c,np.zeros(nk)]
            self.base-=nk*np.log(sd)
            self.order=np.r_[self.order,a+np.arange(nk)*dv+np.median(self.X-x)]
        self.order=np.argsort(self.order,kind='stable')
        self.aux=sparse.hstack(self.nuis,format='csr')
    def design(self,u,c,p,deriv=True):
        r=super().design(u,c[:self.nstar],p,deriv)
        if r is None:return
        addition=self.aux@c[self.nstar:]
        if deriv:
            y,S,D=r
            return y+addition,sparse.hstack([S,self.aux],format='csr'),D
        return r+addition
    def solve_templates(self,G,Y):
        G.sum_duplicates();G.eliminate_zeros()
        f=factor(G,self.order)
        self.band=f.shape[0]-1
        z=np.empty_like(Y)
        z[self.order]=cho_solve_banded((f,True),Y[self.order],check_finite=False)
        assert np.max(abs(G@z-Y))<1.e-5
        return z,2.*np.log(f[0]).sum()
def tests():
    checks=[];rng=np.random.default_rng(3630145)
    for label in ['obsFixed','obsFull','obsPlacebo','obsRigid']:
        for h in [eligible()[0],eligible()[len(eligible())//2]]:
            a=Observer(h,label)
            n=a.n;k=a.k
            u=np.r_[a.ref,np.zeros(n*(k-1))]
            pred=a.design(u,a.c,a.p,False)
            np.testing.assert_allclose(a.data-pred,a.initial,atol=2.e-10)
            for j in range(2):
                if j:
                    u+=rng.normal(0.,.17,len(u))
                    a.c[a.nstar:]=rng.normal(0.,.003,len(a.c)-a.nstar)
                V,b=a.linearize(u,True)
                # Independently derive the template update with sparse LU.
                y,S,D=a.design(u,a.c,a.p)
                r=a.data-y;w=a.w/(1.+a.w*r*r/a.student)
                T=S.T.multiply(w)
                G=(T@S+a.penalty).tocsc()
                lu=sparse.linalg.splu(G)
                x=lu.solve(T@r-a.penalty@a.c)
                err=np.max(abs(a.dc-x))
                det=abs(np.log(abs(lu.U.diagonal())).sum()-2*np.log(factor(G.tocsr(),a.order)[0]).sum())
                assert err<1.e-6 and det<1.e-5,(err,det)
                out=dict(label=label,h=h,trial=j,band=a.band,n_template=len(a.c),n_pixels=len(r),spread=np.ptp(a.corr),
                     derivative=a.derivative_error,loss=a.loss_error,solution=err,det=det)
                print(out,flush=True);checks.append(out)
    bg.save(H/'check_observer.csv',checks)
def fit(label):
    m=Fit(label,segment=Observer)
    m.fit()
    out=[];cats=[]
    for a in m.parts:
        C=a.c
        for (name,lo,nk,sd),T in zip(a.series,a.nuis):
            predicted=T@C[lo:lo+nk]
            out.append(dict(label=label,frame=name,h=a.h,nobs=len(predicted),band=a.band,
                nstar=a.nstar,nk=nk,sd=sd,dispersion=np.std(C[lo:lo+nk]),rms=np.sqrt(np.mean(predicted**2)),
                rel95=np.quantile(abs(predicted),.95),peak=max(abs(predicted))))
        for j,k in enumerate(a.t):
            q=a.ix==j
            add=a.aux@C[a.nstar:]
            cats.append(dict(label=label,h=a.h,index=k,samples=q.sum(),berv=a.corr[j],rms=np.std(add[q])))
    bg.save(BASE/('observer_'+label+'.csv'),out)
    bg.save(BASE/('frame_'+label+'.csv'),cats)
    row=m.trace[-1].copy()
    row.update(log_template_prior=sum(a.base for a in m.parts))
    row['corrected_local']=row['log_local']+row['log_template_prior']
    bg.save(BASE/('logdet_'+label+'.csv'),[row])
if __name__=='__main__':
    if sys.argv[1]=='check':tests()
    else:fit(list(SPECS)[int(os.environ['SLURM_ARRAY_TASK_ID'])])

