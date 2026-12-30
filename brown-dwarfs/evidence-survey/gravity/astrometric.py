"""A direct real-coordinate implementation of the GRAVITY visibility model.

For each baseline and DIT rotate the data, fit a separate complex leakage
polynomial times the measured reference amplitude and share a *real* positive
point-source amplitude per observing file. Whitening in the unrotated axes
retains both covariance and pseudocovariance. The profiled normal equations
are equivalent to projecting out the leakage and transforming the covariance
to a basis of the retained subspace. Do not approximate discarded dimensions
as independent observations.

The two metrology implementations mirror the ESO gravity_astrometry columns
and the ExoGRAVITY/cleanGravity telescope formula, respectively. No off-axis
position is inserted during calibration. Units are metres, radians and mas.
"""
from pathlib import Path
from functools import lru_cache
import numpy as np,os,sys,hashlib,csv,time
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from scipy.ndimage import maximum_filter
from scipy.linalg import block_diag
from numpy.linalg import norm
ROOT=Path(__file__).resolve().parent
FILES=ROOT/'integrations'
OUT=ROOT/'astrometry'
OUT.mkdir(exist_ok=True)
TAU=2.*np.pi
MAS=np.deg2rad(1./3600000.)
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def save(fn,rows):
    with open(OUT/(fn+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
@lru_cache(None)
def archive(hd,i):
    if hd=='206c' and int(i)==-1:return archive('206',5)
    if hd=='c206' and int(i) in (11,17):
        # The same physical on-axis stellar exposure brackets both
        # pointings. Share the measurement, including its calibration.
        keys={'hd','ix','reference'}
        base=15 if int(i)==11 else 21
        left=next(x for x in associations('b206','60834') if int(x['ix'])==base)
        right=next(x for x in associations('c206','60834c') if int(x['ix'])==int(i))
        assert {k:v for k,v in left.items() if k not in keys}=={k:v for k,v in right.items() if k not in keys}
        assert right['role']=='on_axis'
        for tab,names in [('parameters',['key','value']),('masters',['raw','selected','category','archived_md5'])]:
            def config_of(r):
                return sorted(tuple(z[k] for k in names)
                    for z in read(ROOT/(r['hd']+'_recipe_'+tab+'.csv')) if z['reference']==r['reference'])
            a,b=config_of(left),config_of(right)
            assert a and a==b
        return archive('b206',base)
    p=FILES/('obs%s_%s.npz'%(hd,i))
    with np.load(p,allow_pickle=False) as f:return dict(f)
def wavegrid(a):return a['lambda']
def getdata(hd,i,met='flux',flags=19,arc=5.,lowft=0.,normalize=True):
    a=archive(hd,i);w=a['lambda'];n=len(w)
    ft=np.abs(a['VISDATA_FT']).astype(float)
    good=np.isfinite(ft).all(1)&(ft.mean(1)>lowft)
    rej=np.asarray(a['REJECTION_FLAG'],int).reshape(-1)
    good&=(rej&flags)==0
    # Use the wavelength normalization and arclength cut in cleanGravity.
    c=a['PHASE_REF_COEFF'].astype(float)
    t=(w.mean()/w-1.)*w.mean()/np.ptp(w)
    slope=c[:,1:2]+t*(2.*c[:,2:3]+3.*t*c[:,3:4])
    length=np.sum(.5*(np.sqrt(1.+slope[:,1:]**2)+np.sqrt(1.+slope[:,:-1]**2))*(-np.diff(t)),axis=1)
    if arc is not None:good&=length<=arc
    if met=='flux':phase=TAU*a['flux_met'][:,None]/w
    elif met=='pipeline':phase=a['PHASE_MET_TELFC']
    else:raise ValueError(met)
    theta=a['PHASE_REF'].astype(float)-phase-TAU*a['OPD_DISP'].astype(float)/w
    factor=n/np.maximum(ft.sum(1),1.) if normalize else np.ones(len(ft))/float(a['dit'])
    z=a['VISDATA'].astype(np.complex128)*np.exp(1j*theta)*factor[:,None]
    s=a['VISERR'].astype(np.complex128)*factor[:,None]
    valid=good[:,None]&(~a['FLAG'])&np.isfinite(s)&np.isfinite(z)&(abs(s.real)>0.)&(abs(s.imag)>0.)
    return dict(z=z,error=s,valid=valid,theta=theta,mjd=a['MJD'],arclength=length,ft=ft.mean(1),st=a['STA_INDEX'],w=w,
                u=a['UCOORD'],v=a['VCOORD'],pos=a['location'],file=i)
def mean_ref(d):
    z=d['z'].reshape(-1,6,len(d['w']))
    valid=d['valid'].reshape(z.shape)
    n=valid.sum(0)
    y=np.where(valid,z,0.).sum(0)/np.maximum(n,1)
    return np.where(n>0,y,np.nan+1j*np.nan)
def associations(hd,night):
    path=('' if hd in ('206','4747') else str(hd)+'_')+'recipe_associations.csv'
    n=str(night)[:5]
    p=[r for r in read(ROOT/path) if r['hd']==str(hd) and r['night']==n]
    if hd=='984' and n=='59876':
        # Only the bracketed pointing centred on the system is used.
        # The 224,273 mas search field and unbracketed files are excluded.
        p=[r for r in p if int(r['ix']) in [7,8,10,12]]
    if hd=='206c':
        # A exposure at the end of the preceding B block. Sky solutions
        # from the two off-axis pointings therefore have a shared reference.
        assert n=='60127'
        left=next(r for r in associations('206',n) if r['ix']=='5')
        assert left['role']=='on_axis'
        p.insert(0,dict(left,ix='-1',block=p[0]['block'],hd='206c'))
    return p
def ref_key(met='flux',flags=19,arc=5.,ft=.2,normalize=True,**kw):
    return '%s_%d_%s_%s_%d'%(met,flags,'none' if arc is None else '%g'%arc,'%g'%ft,int(normalize))
def ref_file(hd,night):
    return FILES/('refs_%s_%s.npz'%(hd,night))
def compressed_stars(hd,night):
    v=os.environ.get('BD_REF_MEAN','auto')
    if v=='never':return False
    if v=='always':return True
    return ref_file(hd,night).exists() and any(not (FILES/('obs%s_%s.npz'%(hd,r['ix']))).exists()
         for r in associations(hd,night) if r['role']=='on_axis')
def setup(hd,night,met='flux',flags=19,arc=5.,ft=.2,normalize=True,ref='pair',subset=None):
    p=associations(hd,night)
    if subset is not None:p=[r for r in p if int(r['ix']) in subset]
    stars=[int(r['ix']) for r in p if r['role']=='on_axis']
    science=[int(r['ix']) for r in p if r['role']=='off_axis']
    assert stars and science
    d={}
    compact=compressed_stars(hd,night)
    for ids in ([science] if compact else [stars,science]):
        cut=ft*np.mean([np.mean(abs(archive(hd,i)['VISDATA_FT'])) for i in ids])
        for j in ids:d[j]=getdata(hd,j,met,flags,arc,cut,normalize)
    plans={int(q['ix']):q for q in p}
    if compact:
        refs={}
        # The filtering threshold uses the exact list of stellar files.
        with np.load(ref_file(hd,night),allow_pickle=False) as f:
            assert np.array_equal(f['stars'],stars)
            body=f[ref_key(met,flags,arc,ft,normalize)]
            for j,i in enumerate(stars):
                d[i]=dict(mjd=f['mjd'][j],st=f['st'][j],w=f['w'][j])
                refs[i]=body[j]
    else:refs={a:mean_ref(d[a]) for a in stars}
    out=[]
    for i in science:
        target=d[i]
        r=[a for a in stars if plans[a]['block']==plans[i]['block']]
        dt=np.array([np.mean(d[j]['mjd'])-np.mean(target['mjd']) for j in r])
        left=np.where(dt<0)[0];right=np.where(dt>0)[0]
        pair=[left[-1],right[0]]
        ids=pair;weights=np.array([.5,.5])
        if ref in ('before','after','nearest'):
            ids=[{'before':pair[0],'after':pair[1],'nearest':int(np.argmin(abs(dt)))}[ref]]
            weights=np.ones(1)
        elif ref=='time':
            weights=abs(dt[pair][::-1]);weights/=weights.sum()
        elif ref=='block':
            ids=np.arange(len(r));weights=np.ones(len(ids))/len(ids)
        else:assert ref=='pair'
        clear=[r[a] for a in ids]
        assert all(np.array_equal(d[x]['st'][:6],target['st'][:6]) and np.array_equal(d[x]['w'],target['w']) for x in clear)
        refdata=np.array([refs[x] for x in clear])
        mean=weights@refdata.reshape(len(weights),-1);mean=mean.reshape(6,-1)
        amp=(weights@abs(refdata).reshape(len(weights),-1)).reshape(6,-1)
        # Equal application of the stellar phase to the coherence and its errors.
        out.append(dict(target,amplitude=amp,refarg=np.angle(mean),refs=clear,block=plans[i]['block']))
    return out
def solve_basis(R,y,sigd,phase,kind='full'):
    # Rows stack all real and all imaginary components. Return the whitener
    # and reduced QR factors. The model matrix spans *both* leakage quadratures.
    n=len(y);c=np.cos(phase);s=np.sin(phase)
    sr=abs(sigd.real);si=abs(sigd.imag)
    if kind=='circular':
        sr=si=np.sqrt(.5*(sr**2+si**2))
    elif kind=='flat':
        sr=si=np.full(len(sigd),np.median(abs(sigd))/np.sqrt(2.))
    else:assert kind=='full'
    a=c/sr;b=s/sr;d=-s/si;e=c/si
    y0=np.r_[a*y.real+b*y.imag,d*y.real+e*y.imag]
    X=np.block([[a[:,None]*R,b[:,None]*R],[d[:,None]*R,e[:,None]*R]])
    Q,H=np.linalg.qr(X,mode='reduced')
    assert np.linalg.cond(H)<1.e7
    resid=y0-Q@(Q.T@y0)
    return (a,b,d,e),Q,resid
class Row:
    """One DIT and baseline. Profile a complex smooth leakage term."""
    def __init__(self,d,i,degree=4,kind='full',trim=0,red=0.):
        b=i%6;L=d['amplitude'][b];r=d['refarg'][b];w=d['w']
        good=d['valid'][i]&np.isfinite(L+r)&(L>0.)
        if trim:good[:trim]=False;good[-trim:]=False
        x=(w-w.mean())/np.ptp(w)*2.
        R=L[good,None]*np.polynomial.legendre.legvander(x[good],degree)
        self.file=d['file'];self.b=b;self.dit=i//6;self.block=d['block'];self.n=good.sum()
        self.skip=(self.n<=degree+6)
        if self.skip:return
        y=d['z'][i,good]*np.exp(-1j*r[good])
        sd=d['error'][i,good]
        ph=d['theta'][i,good]-r[good]
        self.H,self.Q,self.y=solve_basis(R,y,sd,ph,kind)
        self.red=red
        self.L=L[good]*(w[good]/w.mean())**red
        self.w=w[good];self.phase=ph;self.err=sd;self.response=R;self.values=y
        self.uv=np.array([d['u'][i],d['v'][i]])*TAU*MAS/2.2e-6
        self.nu=2.2e-6/self.w;self.time=d['mjd'][i]
        self.chi=self.y@self.y
    def direct(self,xy,test=False):
        a,b,d,e=self.H
        M=self.L*np.exp(-1j*(self.uv@xy)*self.nu)
        z=np.r_[a*M.real+b*M.imag,d*M.real+e*M.imag]
        h=z-self.Q@(self.Q.T@z)
        return np.array([self.y@h,h@h])
    def dense(self,xy):
        # Independent test using an unweighted projector onto the null space
        # of the leakage and an explicit real covariance after projection.
        from scipy.linalg import null_space
        U=null_space(self.response.T)
        c=np.cos(self.phase);s=np.sin(self.phase);u=self.err.real**2;v=self.err.imag**2
        rr=u*c*c+v*s*s;ii=u*s*s+v*c*c;ri=(u-v)*c*s
        def project(a):return (U.T*a)@U
        Cov=np.block([[project(rr),project(ri)],[project(ri),project(ii)]])
        M=self.L*np.exp(-1j*(self.uv@xy)*self.nu)
        Y=np.stack([self.values,M])
        Y=np.c_[Y.real@U,Y.imag@U]
        return Y@np.linalg.solve(Cov,Y[1])
    def spline(self,center,radius,step=.35,baseline=False):
        # Demodulate by the 2.2 micron carrier phase. The residual envelope
        # varies only across the fractional spectral band. Interpolate the
        # complex numerator and both harmonics of the real denominator.
        a,b,d,e=self.H;n=self.n;u=self.uv
        bound=radius*abs(u).sum()+1.
        k0=u@center
        t=np.arange(-bound,bound+step,step)+k0
        self.factored=baseline
        if baseline:
            # With a free amplitude on each baseline the projected response
            # vanishes at zero geometric delay. The smooth reference L is
            # an exact leakage column. Remove it analytically, factor t out
            # of the amplitude, and square after projection to avoid cancellation.
            # A quadratic colour multiplier also lies in the leakage span.
            if self.red==2.:
                assert self.response.shape[1]>=3
            else:assert np.allclose(self.L,self.response[:,0],rtol=1.e-10,atol=0.)
            u=-1j*(self.nu-1.)
            y=t[:,None]
            mod=self.L*np.divide(np.expm1(y*u),y,where=y!=0.,out=np.tile(u,(len(t),1)))
            Z=np.c_[mod*(a-1j*b),mod*(d-1j*e)]
            E=Z-(Z@self.Q)@self.Q.T
            N=E@self.y
            B0=.5*np.sum(abs(E)**2,axis=1)
            B2=.5*np.sum(E**2,axis=1)
        else:
            mod=self.L*np.exp(-1j*t[:,None]*(self.nu-1.))
            Z=np.c_[mod*(a-1j*b),mod*(d-1j*e)]
            T=Z@self.Q
            if getattr(self,'positive_norm',False):
                # Near zero delay evaluate the norm of the projected
                # columns directly. Subtraction of squared norms cancels.
                E=Z-T@self.Q.T
                N=E@self.y
                B0=.5*np.sum(abs(E)**2,axis=1)
                B2=.5*np.sum(E**2,axis=1)
            else:
                N=Z@self.y
                B0=(np.sum(abs(Z)**2,axis=1)-np.sum(abs(T)**2,axis=1))*.5
                B2=(np.sum(Z**2,axis=1)-np.sum(T**2,axis=1))*.5
        self.curve=CubicSpline(t,np.stack([N,B0,B2],axis=1),extrapolate=False)
    def interp(self,points):
        t=points@self.uv
        a=np.exp(-1j*t)
        N,B0,B2=np.moveaxis(self.curve(t),-1,0)
        if self.factored:return np.array([t*(N*a).real,t*t*(B0+B2*a**2).real])
        return np.array([(N*a).real,(B0+B2*a**2).real])
def rows(d,degree=4,kind='full',trim=0,red=0.):
    out=[]
    for obs in d:
        for i in range(len(obs['mjd'])):
            r=Row(obs,i,degree,kind,trim,red)
            if not r.skip:out.append(r)
    assert out
    return out

class Surface:
    def __init__(self,records,center,radius=35.,ds=.35,mode='file',crossing=False):
        self.r=records;self.origin=np.asarray(center);self.radius=radius
        self.files=np.array([r.file for r in records]);self.dits=np.array([r.dit for r in records]);self.baseline=np.array([r.b for r in records])
        self.stamps=np.array([r.time for r in records])
        group={'file':self.files,'dit':self.files*1000+self.dits,'baseline':self.files*10+self.baseline,
               'shared':self.files*0}[mode]
        self.labels,G=np.unique(group,return_inverse=True)
        self.groups=G.ravel();self.W=np.eye(len(self.labels))[self.groups].T
        self.total=sum(r.chi for r in records)
        # A field containing the primary can have vanishing template
        # norms at small geometric delay even for shared file amplitudes.
        # Remove the exact constant leakage before projection and interpolate
        # the factored response. The spectral-slope control has no such
        # constant response, and receives a separate, finer grid.
        # Flagging can leave just one usable baseline for a DIT.
        # At zero delay even a field far from the star can then have
        # zero template norm in this group. Keep the same likelihood.
        sparse=mode in ('baseline','dit')
        self.factored=sparse or crossing and np.allclose(self.r[0].L,self.r[0].response[:,0],atol=0.,rtol=1.e-10)
        self.ds=min(ds,.075 if sparse else .14 if self.factored else .10) if sparse or crossing else ds
        if crossing=='inside' and self.r[0].red==2.:
            self.factored=True
        for r in self.r:
            r.positive_norm=crossing=='inside'
            r.spline(self.origin,radius+2.,self.ds,self.factored)
        import spline_uv
        self.kernel=spline_uv.Kernel(self) if spline_uv.enabled(len(self.r)) else None
    def refresh(self):
        # Only needed after explicitly changing an observed spectrum.
        if self.kernel is not None:self.kernel=type(self.kernel)(self)
    def terms(self,points):
        if self.kernel is not None:return self.kernel.values(points)
        points=np.asarray(points)
        return np.stack([v.interp(points) for v in self.r])
    def combine(self,A,weights=None,sign=1.):
        W=self.W if weights is None else self.W*weights
        if self.kernel is not None and A.ndim>=3:
            # W is sparse when profiling separate DIT / file amplitudes.
            from scipy.sparse import csr_matrix
            N,B=(csr_matrix(W)@A.reshape(len(A),-1)).reshape((len(W),)+A.shape[1:]).swapaxes(0,1)
        else:N,B=np.tensordot(W,A,axes=(1,0)).swapaxes(0,1)
        c=np.maximum(sign*N,0.)/np.maximum(B,1.e-30)
        return np.sum(c*N*sign,axis=0)
    def totals(self,xy):
        if self.kernel is not None:return self.kernel.values(xy,'main').swapaxes(0,1)
        return np.tensordot(self.W,self.terms(xy),axes=1).swapaxes(0,1)
    def get(self,xy,weights=None,sign=1.):
        if self.kernel is None or (weights is not None and np.any(weights<0.)):
            return self.combine(self.terms(np.array(xy)),weights,sign)
        n,b=self.kernel.values(xy,'main',weights).swapaxes(0,1)
        return np.sum(np.maximum(sign*n,0.)**2/np.maximum(b,1.e-30),axis=0)
    def exact(self,p,w=None):
        return self.combine(np.array([v.direct(p) for v in self.r]),w)
    def local(self,x,weights=None,margin=1.6,sign=1.):
        x=np.array(x);b=np.array([x-margin,x+margin]).T
        f=lambda t:-self.get(t,weights,sign)
        fit=minimize(f,x,method='L-BFGS-B',bounds=b,options=dict(eps=2.e-6,gtol=.0003,ftol=1.e-13,maxiter=100))
        mx=-fit.fun;xx=fit.x
        step=.004
        s,t=np.eye(2)*step
        H=np.zeros((2,2))
        for i,u in enumerate((s,t)):H[i,i]=(f(xx+u)+f(xx-u)+2*mx)/step**2
        H[0,1]=H[1,0]=(f(xx+s+t)+f(xx-s-t)-f(xx+s-t)-f(xx-s+t))/(4*step**2)
        # Delta chi^2 = dx^T H dx / 2.
        C=2.*np.linalg.pinv(H);sig=np.sqrt(np.maximum(np.diag(C),0.))
        return dict(east=xx[0],north=xx[1],gain=mx,formal_E=sig[0],formal_N=sig[1],
                    formal_rho=C[0,1]/max(np.prod(sig),1.e-20),ok=int(fit.success),
                    boundary=int(max(abs(xx-x))>margin-.002))
    def top(self,axis,score,number=12,weights=None,sign=1.):
        p=(score==maximum_filter(score,size=3))&(score>0.)
        ind=np.argwhere(p);s=score[p]
        peaks=[]
        for y,x in ind[np.argsort(-s)]:
            start=self.origin+axis[[x,y]]
            if any(np.hypot(v['east']-start[0],v['north']-start[1])<.7 for v in peaks):continue
            v=self.local(start,weights,margin=.95,sign=sign)
            if any(np.hypot(v['east']-q['east'],v['north']-q['north'])<.08 for q in peaks):continue
            v['rank_start']=len(peaks)+1
            peaks.append(v)
            if len(peaks)>=number:break
        peaks=sorted(peaks,key=lambda d:-d['gain'])
        return [dict(v,rank=i+1,drop=peaks[0]['gain']-v['gain']) for i,v in enumerate(peaks)]
    def grid(self,step=.4,cuts=None):
        axis=np.linspace(-self.radius,self.radius,2*int(np.ceil(self.radius/step))+1)
        points=np.stack(np.meshgrid(axis,axis),axis=-1).reshape(-1,2)+self.origin
        n=len(axis)
        tests=cuts or {'all':None};arr={k:np.zeros(len(points)) for k in tests}
        arr['negative']=np.zeros(len(points))
        for i in range(0,len(points),896):
            if self.kernel is not None and len(tests)==1 and 'all' in tests and tests['all'] is None:
                a,b=self.totals(points[i:i+896])
                assert np.isfinite(a).all() and np.isfinite(b).all()
                for k,t in [('all',1.),('negative',-1.)]:
                    arr[k][i:i+896]=(np.maximum(t*a,0.)**2/np.maximum(b,1.e-30)).sum(0)
                continue
            raw=self.terms(points[i:i+896])
            assert np.isfinite(raw).all()
            for k,w in tests.items():arr[k][i:i+896]=self.combine(raw,w)
            arr['negative'][i:i+896]=self.combine(raw,None,-1.)
        return axis,{k:v.reshape(n,n) for k,v in arr.items()}
    def check(self,points=9):
        rng=np.random.default_rng(590334)
        x=self.origin+(rng.random((points,2))*2.-1.)*self.radius
        a=np.array([self.exact(p) for p in x])
        b=self.combine(self.terms(x))
        return np.max(abs(a-b)),np.max(abs(a-b)/np.maximum(a,1.))
def variants():
    return [('standard',{}),('pipeline',{'met':'pipeline','flags':255}),('tight',{'arc':3.,'ft':.4}),
            ('loose',{'arc':None,'ft':0.}),('time',{'ref':'time'}),('before',{'ref':'before'}),
            ('after',{'ref':'after'}),('allstar',{'ref':'block'}),('order2',{'degree':2}),
            ('order3',{'degree':3}),('order5',{'degree':5}),('order6',{'degree':6}),
            ('order7',{'degree':7}),('circular',{'kind':'circular'}),('flat',{'kind':'flat'}),
            ('trim',{'trim':12}),('red',{'red':2.}),('blue',{'red':-2.}),('no_ft',{'normalize':False}),
            ('shared',{'mode':'shared'}),('independent_dits',{'mode':'dit'}),('independent_baselines',{'mode':'baseline'}),
            ('allreject',{'flags':255}),('order6_pipeline',{'met':'pipeline','flags':255,'degree':6})]
def model(hd,night,v=0,subset=None,radius=35.,ds=.32):
    label,k=variants()[v]
    k=dict(k);mode=k.pop('mode','file')
    control={key:k.pop(key) for key in ['degree','kind','trim','red'] if key in k}
    if hd=='cd':
        from cd_target import science
        a=science(night,subset=subset,label=label,**k)
        if radius==35.:radius=65.
    else:a=setup(hd,night,subset=subset,**k)
    r=rows(a,**control)
    origin=np.mean([t['pos'] for t in a],axis=0)
    if hd=='c206' and str(night)[:5] in ('59454','60462','60465'):
        # Include the full region within 50 mas of the fiber center.
        if radius==35.:radius=50.
    if hd=='c206' and str(night)[:5]=='60834' and radius==35.:radius=95.
    if hd=='984' and str(night)[:5]=='59454':
        # The original search field is displaced from the orbit. Include
        # the whole region and keep the true fiber coordinates in each DIT.
        origin=np.array([209.,188.]);radius=65.
    if hd=='72946' and str(night)[:5]=='60023':
        # The archive gives (283,-52) mas. Search both the fiber offset
        # and the extrapolated orbit without moving either measurement.
        origin=np.array([216.,-42.]);radius=100.
    crossing=hd=='c206' and str(night)[:5] in ('60834','60462','60465')
    if hd=='c206' and str(night)[:5] in ('60462','60465'):
        assert np.max(abs(origin))<radius
        crossing='inside'
        ds=min(ds,.105)
    if hd=='j206' and str(night)[:5]=='60491':
        # Fibre (26,62), historical forecast (~67,22). Include both,
        # the stellar null and 50 mas around the first-epoch solution.
        # Do not move the absolute fibre coordinates of any exposure.
        origin=np.array([46.,42.]);radius=72.
        crossing='inside';ds=min(ds,.105)
    surface=Surface(r,origin,radius,ds,mode=mode,crossing=crossing)
    surface.refpairs={v["file"]:tuple(v["refs"]) for v in a if "refs" in v}
    return label,surface
def location(point):return np.array([point['east'],point['north']])
def published(hd,night):
    night=str(night)
    if hd=='206c':return None
    if hd=='72946':
        return {'59244':np.array([155.95,96.41]),'59604':np.array([159.67,37.78])}.get(str(night)[:5])
    if hd in ('c206','b206','h206','j206'):
        target='B' if hd in ('b206','h206') else 'c'
        a=[x for x in read(ROOT.parent/'inputs'/'gravity.csv') if x['body']==target and int(float(x['mjd']))==int(night[:5])]
        if not a:return None
        return np.array([float(a[0][v]) for v in ('east','north')])
    if hd=='cd':
        from cd_phase import PUBLISHED
        return PUBLISHED[['59859','60221'].index(str(night))]
    p=read(ROOT.parent/'inputs'/'gravity.csv') if hd=='206' else read(ROOT/'roberts_2026_table4.csv')
    for r in p:
        if (r.get('hd')==hd or hd=='206' and r.get('body')=='B') and int(float(r['mjd']))==int(night[:5]):
            return np.array([float(r['east']),float(r['north'])])
    return None
def cuts(s):
    a={'all':None}
    z=s.stamps;files=s.files
    if len(np.unique(files))>1:
        for i in np.unique(files):
            a['only_f%d'%i]=(files==i)
            a['drop_f%d'%i]=(files!=i)
        a['early']=(z<np.median(z));a['late']=(z>=np.median(z))
    a['even']=(s.dits%2==0);a['odd']=(s.dits%2==1)
    for j in range(6):a['omit_b%d'%j]=(s.baseline!=j)
    for i in range(4):
        keep=np.array([i not in ab for ab in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]])
        a['omit_t%d'%i]=keep[s.baseline]
    return {k:v for k,v in a.items() if v is None or v.any()}
def run(hd,night,v=0,ids=None,step=.4,radius=35.,ds=.32,tag=None):
    start=time.time()
    label,s=model(hd,night,v,subset=ids,radius=radius,ds=ds)
    name=tag or str(night)+'_'+label
    pub=published(hd,night)
    aerr,rerr=s.check()
    test=s.r[len(s.r)//2]
    dense=None
    if v==0:
        dense=test.dense(s.origin)
        dense=np.max(abs(test.direct(s.origin)-dense)/np.maximum(1.,abs(dense)))
        assert dense<1.e-6,dense
    print(name,'reference',s.origin,'records',len(s.r),'precision',aerr,rerr,dense,time.time()-start,flush=True)
    assert rerr<2.e-4 and aerr<.15,(aerr,rerr)
    mask=cuts(s) if v==0 else {'all':None}
    axis,z=s.grid(step,mask)
    output=[];regions=[]
    for k,h in z.items():
        l=s.top(axis,h,number=12 if k=='all' else 3,weights=mask.get(k),sign=-1. if k=='negative' else 1.)
        if not l:continue
        for r in l:
            if pub is not None:r.update(offset_E=r['east']-pub[0],offset_N=r['north']-pub[1],dist=norm(location(r)-pub))
            output.append(dict(hd=hd,night=night,variant=label,test=k,**r))
        regions.append(dict(hd=hd,night=night,variant=label,test=k,**l[0],
                    gap=l[0]['gain']-l[1]['gain'] if len(l)>1 else np.nan))
        if k=='all':
            p=location(l[0]);exact=s.exact(p)
            score=regions[-1]
            if (hd=='c206' and str(night)[:5] in ('60462','60465')) or hd in ('h206','j206'):
                assert 0.<=l[0]['gain']<=s.total and abs(exact-l[0]['gain'])<.30,(l[0],exact)
            score.update(total_chi=s.total,nrow=len(s.r),nfiles=len(set(s.files)),valid=sum(q.n for q in s.r),
               peak_error=exact-l[0]['gain'],dense=dense,interp_max=aerr,interp_relative=rerr,
               avg_epoch=np.mean(s.stamps),min_epoch=min(s.stamps),max_epoch=max(s.stamps))
            if pub is not None:
                close=s.local(pub,margin=.65)
                score.update(at_published=s.exact(pub),local_published=close['gain'],local_E=close['east'],local_N=close['north'])
            print('peak',score,flush=True)
            if v==0:np.savez_compressed(OUT/('surface_'+name+'.npz'),axis=axis,center=s.origin,score=h,negative=z['negative'])
    save('peaks_'+name,output);save('solutions_'+name,regions)
    print(name,'done',time.time()-start,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('hd');p.add_argument('night');p.add_argument('variant',nargs='?',type=int,default=0)
    p.add_argument('--ids',nargs='+',type=int);p.add_argument('--tag');p.add_argument('--step',type=float,default=.4)
    p.add_argument('--radius',type=float,default=35.);p.add_argument('--ds',type=float,default=.32)
    a=p.parse_args()
    run(a.hd,a.night,a.variant,a.ids,a.step,a.radius,a.ds,a.tag)

