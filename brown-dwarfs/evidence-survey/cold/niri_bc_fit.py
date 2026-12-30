"""Check whether the seeing-limited Gemini data independently resolve BC.

In particular, a change in the PSF ellipticity can imitate the first
non-radial moment of a double source. Compare several PSF models, both
bands and each dither before deciding whether to use a position. No
alternative reduction of a frame counts as new data.
"""
from niri_plate import *
import ao_motion as motion
from scipy.ndimage import shift
def predict(out):
    t=np.array([(55238.59-motion.REF)/motion.Y])
    stats=[]
    for model in ['hold','catalog']:
        for i in range(8):
            with np.load(motion.BASE/f'BCmain_{model}_log_{i}.npz')as f:
                R=f['pars'];w=f['w']
            w=w/w.sum()
            vals=motion.predict(R,t)[:,0]
            E,N=vals.T
            a=dict(source=model,rep=i,n=len(w),ess=1./(w@w))
            for key,V in [('E',E),('N',N),('pa',np.rad2deg(np.arctan2(E,N))%360.),('sep',np.hypot(E,N))]:
                motion.qstats(a,key,V,w)
            stats.append(a)
    save(out/'bc_held.csv',stats)
    v=np.array([[a['E50'],a['N50']]for a in stats if a['source']=='hold'])
    print(v.mean(0),v.std(0))
def one(raw,r,h,mode,forced):
    X,Y=coord(len(raw));R=np.hypot(X,Y)
    ell='round'not in mode
    m='halo'in mode
    # Fit near the seeing centroid. Reject large isolated deviations
    # but retain all phases of the extended source and its broad wings.
    width=34. if 'short'in mode else 43.
    bg=np.median(raw[R>44.]);s=max(mad(raw[R>44.]),.05)
    U=raw-bg;B=median_filter(U,3)
    use=(R<width)&(abs(U-B)<np.maximum(6.*s,.50*abs(B)))
    u,v=X[use],Y[use]
    data=U[use]
    unit=max(float(r['peak']),s)
    sig=(s*s+abs(data)/max(1.,float(h['frames'])*12.))**.5
    cd=np.array([[float(h['cd11']),float(h['cd12'])],[float(h['cd21']),float(h['cd22'])]])
    a,b,c=np.linalg.svd(cd)
    rot=21.9*(a@c)
    base=[0.,0.,np.log(unit),26.,3.2,0.,0.,0.]
    lower=[-12.,-12.,np.log(unit/5.),7.,1.15,-4.*s,-s*.1,-s*.1]
    upper=[12.,12.,np.log(unit*4.),47.,10.,4.*s,s*.1,s*.1]
    if ell:
        base+=[0.,0.];lower+=[-.45,-.45];upper+=[.45,.45]
    if m:
        base+=[.12,44.];lower+=[0.,26.];upper+=[2.,90.]
    d0=len(base)
    free='ratio'in mode
    def calc(par,off=None):
        dx,dy,flux,w,p,sky,x,y=par[:8];a,e=par[8:10]if ell else (0.,0.)
        if len(par)>d0:d=par[d0:d0+2]
        else:d=off
        frac=(par[-1]if free and len(par)==d0+3 else .84)
        def psf(i,j):
            z=moffat(i,j,w,a,e,p)
            if m:
                b,f=par[d0-2:d0];z+=b*moffat(i,j,f,a*.5,e*.5,1.85)
            return z
        i=u-dx;j=v-dy
        if d is not None:
            t=frac/(1.+frac)
            model=(1.-t)*psf(i+d[0]*t,j+d[1]*t)+t*psf(i-d[0]*(1.-t),j-d[1]*(1.-t))
        else:model=psf(i,j)
        return (data-(sky+x*u+y*v+np.exp(flux)*model))/sig
    def ls(p,l=lower,b=upper,off=None):
        return least_squares(calc,p,bounds=(l,b),args=(off,),loss='soft_l1',f_scale=2.,x_scale='jac',
                ftol=2.e-7,gtol=1.e-7,max_nfev=115)
    single=ls(base);pair0=ls(single.x,off=np.linalg.solve(rot,forced))
    trials=[]
    for pa in [5.,65.,125.,185.,245.,305.]:
        d=14.*np.array([np.cos(np.radians(pa)),np.sin(np.radians(pa))])
        q=ls(np.r_[single.x,d,([.84]if free else [])],lower+[-24.,-24.]+([.32]if free else []),
                   upper+[24.,24.]+([1.]if free else []))
        trials.append(q)
    sol=min(trials,key=lambda t:t.cost)
    dv=sol.x[d0:d0+2];sky=rot@dv
    v0=np.linalg.norm(sky)
    pa=np.rad2deg(np.arctan2(*sky))%360.
    err=min(np.linalg.norm(sky-forced),np.linalg.norm(sky+forced))
    return dict(i=r['i'],file=r['file'],mode=mode,band=r['band'],n=len(data),peak=unit,noise=s,
             n_ok=sum(int(q.success)for q in trials),same=sum(q.cost-sol.cost<1. for q in trials),ok=int(sol.success),
             single=single.cost,original=pair0.cost,best=sol.cost,gain=single.cost-sol.cost,held=single.cost-pair0.cost,
             rms=mad(sol.fun),E=sky[0],N=sky[1],pa=pa,axial=pa%180.,sep=v0,dE=forced[0],dN=forced[1],dpos=err,
             ratio=sol.x[-1]if free else .84,seeing=single.x[3]*21.9,w=sol.x[3]*21.9,
             ellipt=np.hypot(*sol.x[8:10])if ell else 0.,ell0=np.hypot(*single.x[8:10])if ell else 0.)
def fit(mode):
    R=rd(NS/'bc_cut.csv')
    H={r['file']:r for r in rd(NS/'thermal.csv')}
    with np.load(NS/'bc_cut.npz')as f:x=f['im'].astype(float)
    pred=rd(DEST/'bc_held.csv')
    off=np.mean([[float(v['E50']),float(v['N50'])]for v in pred if v['source']=='hold'],0)
    out=[]
    for i,r in enumerate(R):
        assert int(r['i'])==i
        z=one(x[i],r,H[r['file']],mode,off)
        print(i,mode,*[round(z[k],2)for k in ('gain','held','axial','sep','dpos')],flush=True)
        out.append(z)
    save(DEST/f'bc_fit_{mode}.csv',out)
if __name__=='__main__':
    DEST.mkdir(exist_ok=True,parents=True)
    if sys.argv[1]=='predict':predict(DEST)
    else:fit(sys.argv[1].split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))])
