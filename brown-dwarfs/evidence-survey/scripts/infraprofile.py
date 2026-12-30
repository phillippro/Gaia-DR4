"""Response of the physical fits to uncertain HiRISE template profiles.

These are sensitivity multipliers under a working Gaussian pixel model, not
additional velocities. The 2024 target label does not specify which object
fed the spectrograph. Retain the labelled 2025 pointing separately. Include
all six templates and a stellar-velocity control. Simulations and borrowed
template velocities are never inserted as RV measurements.
"""
from archival import *
from scipy.interpolate import CubicSpline
from scipy.special import log_ndtr
from scipy.ndimage import gaussian_filter1d
from scipy.integrate import quad
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss
import sys
def locations(tag):
    f=D/'hirise'/(tag+'_info.csv')
    with f.open() as g:times=np.array([float(r['mjd']) for r in csv.DictReader(g) if r['role']=='offset'])
    return [np.mean(times[times.astype(int)==k]) for k in np.unique(times.astype(int))]
def predicted(m,j,rep,folder,t,n):
    k=m.k;h=HOSTS[j]
    rng=np.random.default_rng(919356+int(k)*13+rep*10+j)
    path,info=list(list_results(k,j,folder))[rep]
    with np.load(path) as f:
        ii=resamp(probability(f['lw']),n,rng)
        x=f['x'][ii]
    gamma,variance=gaia_anchor(m,x,h)
    R,A,B=predict(m,x,h,np.asarray(t))
    u=A[:,:,2]*.001+gamma[:,None]*.001
    v=B[:,:,2]*.001+gamma[:,None]*.001
    np.testing.assert_allclose((v-u)*1.e3,R[:,:,2],rtol=1.e-10,atol=1.e-6)
    return u,v,variance*1.e-6,info['seed']
def make_scores(b,h,amp,scale):
    # One positive unknown relative line strength per visit.
    a=b/(scale*scale);d=h/(scale*scale)
    z=a/np.sqrt(d+1./amp**2)
    return 2.*np.exp(.5*z*z+log_ndtr(z)-.5*np.log1p(d*amp*amp))
def profile(q,t,mask,apt,amp,sigma,scale):
    # Score curves at full sub-pixel resolution. The velocity grid is
    # 0.75 km/s. Uncertain calibration on each night is integrated over it.
    frames=np.stack([q['n%d_%d'%(int(v),mask)][:,apt] for v in t])
    step=.15
    vel=np.arange(-90.,90.+.49*step,step)
    G=CubicSpline(q['vel'],frames,axis=3)(vel)
    assert G[:,:,1].min()>0.
    score=make_scores(G[:,:,0],G[:,:,1],amp,scale)
    if sigma>0.:score=gaussian_filter1d(score,sigma/step,axis=-1,truncate=6.)
    return vel,score
def integrate(v,s,Y,variance,zero,n=33):
    # Same possible velocity reference error for all epochs. Combine
    # templates only after multiplying scores from individual nights.
    if zero<0.:
        u,w=leggauss(n*2+1);u=u*20.;w=w*.5
    else:
        u,w=hermgauss(n);u=np.sqrt(2.)*u;w=w/np.sqrt(np.pi)
    g=np.broadcast_to(u,(len(Y),len(u))) if zero<0 else np.sqrt(variance+zero**2)[:,None]*u
    a=np.zeros(len(Y))
    for i in range(s.shape[1]):
        h=1.
        for k in range(s.shape[0]):
            r=Y[:,k,None]+g
            h=h*np.interp(r,v,s[k,i],left=1.,right=1.)
        a+=(h*w).sum(1)
    return a/s.shape[1]
def trial(k,rep,n):
    m=Model(k)
    if k=='206893':
        t=locations('early24')+locations('sepB')
        seq={'labelled':[2],'ambiguous':[0,1],'assume_B':[0,1,2]}
        folder=['fringe_jul_main_hill'];scheme='jul'
    else:
        t=locations('apr4')+locations('apr5')
        seq={'labelled':[0,1],'first':[0],'second':[1]}
        folder=['main','slice','third'];scheme='core'
    p=[predicted(m,j,rep,folder,t,n) for j in range(4)]
    ts=np.array(t);out=[];checks=[]
    with np.load(D/'hirise'/'profile.npz') as q:
        for mask,apt,amp,sigma,scale in [(90,0,.05,1.,1.),(97,0,.05,1.,1.),(90,0,.05,.2,1.),
                              (90,0,.05,2.,1.),(90,0,.02,1.,1.),(90,0,.10,1.,1.),
                              (90,0,.05,1.,1.5),(90,1,.05,1.,1.),(90,2,.05,1.,1.)]:
            vel,S=profile(q,ts,mask,apt,amp,sigma,scale)
            err=0.
            for frame in ts:
                b,h=q['n%d_%d'%(int(frame),mask)][0,apt,:,111]
                g=lambda a:np.exp((b*a-.5*h*a*a)/(scale*scale)-.5*(a/amp)**2)*np.sqrt(2./np.pi)/amp
                y,e=quad(g,0.,10.*amp,epsabs=1.e-10)
                err=max(err,abs(y/make_scores(b,h,amp,scale)-1.))
            assert err<1.e-6
            for zero in [0.,1.,3.,-1.]:
                for label,ids in seq.items():
                    row=dict(hd=k,scheme=scheme,rep=rep,n=n,mask=mask,aperture=apt,amp=amp,sigma=sigma,scale=scale,zero=zero,
                             sequence=label,nights=len(ids),amp_error=err)
                    tests=[]
                    for j,(a,b,vr,seed) in enumerate(p):
                        row['seed%d'%j]=seed
                        v=integrate(vel,S[ids],b[:,ids],vr,zero)
                        x=np.log(v.mean())
                        row['log%d'%j]=x;row['eff%d'%j]=ess(v);row['err%d'%j]=v.std()/v.mean()/np.sqrt(len(v))
                        u=integrate(vel,S[ids],a[:,ids],vr,zero)
                        row['logA%d'%j]=np.log(u.mean())
                        if rep==0:
                            high=integrate(vel,S[ids],b[:192,ids],vr[:192],zero,65)
                            tests.append(abs(np.log(v[:192].mean()/high.mean())))
                    for name,i,h in [('B0',2,0),('AB_A',3,1),('A0',1,0)]:
                        row[name]=row['log%d'%i]-row['log%d'%h]
                    row['check']=max(tests) if tests else ''
                    out.append(row)
            print(k,rep,mask,apt,amp,sigma,scale,flush=True)
    write('hprof_%s_%d'%(k,rep),out)
if __name__=='__main__':
    i=int(sys.argv[1]);trial(['206893','72946'][i%2],i//2,int(sys.argv[2]))
