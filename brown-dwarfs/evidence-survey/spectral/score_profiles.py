"""Score the six reserved CD-35 2722 B spectral epochs once available.

Run: python3 spectral/score_profiles.py six_dates.csv covariance.npy

Give CSV columns day,velocity_ms,even_ms,odd_ms in the order of the six
'future' rows of future_spectra.csv. These are UNPENALIZED jointly extracted
Doppler and 5 km/s kernel coefficients in m/s, from one new reduction of the
six spectra. Fit a new template. Sign follows profile_segments.kernels.
Each of the three columns has its own arbitrary zero point. The covariance
must include shared calibration and template errors, including correlations
between all three measures. Do not add the fitted astrophysical jitter.

covariance.npy is a single 18 x 18 numpy array, (m/s)^2, all 6 V, then all
6 Even, then all 6 Odd. Or supply the 15 x 15 matrix after projecting each
group of six with scipy.linalg.helmert(6). Use all six visits exactly once.
The printout gives held-out log densities in velocity-contrast space
conditional on the measured profiles. This is an alternative to all
overlapping scalar-RV scores. It should never be combined with them.
"""
from pathlib import Path
from scipy.linalg import helmert
from scipy.special import logsumexp
import argparse,csv
import numpy as np
D=Path(__file__).resolve().parent
Q=helmert(6)
H=np.kron(np.eye(3),Q)
SD=750.
def epochs():
    with (D/'future_spectra.csv').open() as f:
        return [r for r in csv.DictReader(f) if r['role']=='future']
def data(path,cov):
    with open(path) as f:
        a=list(csv.DictReader(f))
    if [r['day'] for r in a]!=[r['day'] for r in epochs()]:
        raise ValueError('Need the six reserved dates in chronological order.')
    y=np.array([[float(r[name+'_ms']) for r in a] for name in ('velocity','even','odd')])
    if not np.all(np.isfinite(y)):raise ValueError('Non-finite measurements')
    return H@y.ravel(),project(np.load(cov,allow_pickle=False))
def project(c):
    if c.shape not in ((15,15),(18,18)) or not np.all(np.isfinite(c)):
        raise ValueError('Need a finite 18x18 or 15x15 covariance in (m/s)^2.')
    if not np.allclose(c,c.T,atol=1.e-6,rtol=1.e-8):raise ValueError('Asymmetric covariance')
    if c.shape==(18,18):
        if np.min(np.linalg.eigvalsh(c))< -1.e-8*np.max(np.diag(c)):raise ValueError('Invalid covariance')
        c=H@c@H.T
    if np.min(np.linalg.eigvalsh(c))<=0.:raise ValueError('Non-positive contrast variance')
    return .5*(c+c.T)
def mixture(name,sat,count=3):
    assert name in ('fixed','joint') and sat in (0,1)
    zz=[];parts=[];sizes=[]
    t=[float(r['bjd']) for r in epochs()]
    for r in range(count):
        with np.load(D/'profiles'/('forecast_%s_%d.npz'%(name,r))) as h:
            np.testing.assert_allclose(h['dates'],t,atol=1.e-6,rtol=0.)
            def grab(k):return h[k+str(sat)].astype(float)
            n=int(h['n']);L=np.zeros((n,6,6))
            a,b=np.tril_indices(6);L[:,a,b]=grab('L')
            assert np.all(L.diagonal(axis1=1,axis2=2)>0)
            V=Q@L
            parts.append(dict(mu=grab('mean')@Q.T,cov=V@V.transpose(0,2,1),
                              slope=np.column_stack([grab('even'),grab('odd')]),
                              P=grab('P'),K=grab('K'),rep=np.full(n,r)))
            zz.append(float(grab('z')));sizes.append(n)
    x={key:np.concatenate([part[key] for part in parts]) for key in parts[0]}
    x['lw']=np.repeat(np.array(zz)-logsumexp(zz)-np.log(sizes),sizes)
    x['logz']=logsumexp(zz)-np.log(len(zz))
    return x
def matrices(x,R):
    # Posterior in contrast space with flat v and N(0,SD^2) shape priors.
    # For a single draw, W maps (v,e,o) to v-lambda_e e-lambda_o o.
    # Multiplying N(W b; Q mu, W C W' + Q V Q') by the density of the
    # measured shapes recovers the joint normalized Gaussian, no Jacobian.
    update=np.eye(15)
    update[:,5:]-=np.linalg.solve(R[5:,5:]+np.eye(10)*SD**2,R[5:]).T
    C=update@R
    W=np.concatenate([np.ones((len(x['mu']),1)),-x['slope']],axis=1)
    W=np.kron(W,np.eye(5)).reshape(-1,5,15)
    U=W@update
    np.testing.assert_allclose(U[:,:,:5],np.broadcast_to(np.eye(5),U[:,:,:5].shape))
    B=-U[:,:,5:]
    G=W@C@W.transpose(0,2,1)+x['cov']
    A=np.linalg.cholesky(G)
    F=np.linalg.inv(A)
    constant=x['lw']-np.log(A.diagonal(axis1=1,axis2=2)).sum(axis=1)-2.5*np.log(2.*np.pi)
    return dict(B=B,G=G,F=F,mu=x['mu'],norm=constant,lw=x['lw'])
def score(y,m,verbose=False):
    y=np.atleast_2d(y)
    assert y.shape[1]==15
    delta=y[:,:5,None]-m['mu'].T[None]-np.einsum('rij,nj->nir',m['B'],y[:,5:],optimize=True)
    err=np.einsum('rij,njr->nir',m['F'],delta)
    z=m['norm'][None,:]-.5*np.einsum('nij,nij->nj',err,err)
    v=logsumexp(z,axis=1)
    if verbose:
        w=np.exp(z-v[:,None])
        return v,1./np.sum(w*w,axis=1),np.max(w,axis=1)
    return v
def run(y,R,count):
    z={};val={};runs={}
    for opt in ('fixed','joint'):
        for j in (0,1):
            key=opt+str(j)
            x=mixture(opt,j,count)
            z[key]=x['logz']
            m=matrices(x,R)
            dens,ess,hi=score(y,m,True)
            val[key]=dens[0]
            print('%s   held ln p = %.5f    draw ESS = %.1f   largest weight = %.4f'%(key,dens[0],ess[0],hi[0]))
            if ess[0]<100. or hi[0]>.05:
                print('  Caution: low ESS. Refit with the new observations before interpreting.')
            runs[key]=[]
            for r in range(count):
                sel=x['rep']==r
                one={k:v[sel] for k,v in m.items()}
                runs[key].append(score(y,one)[0]-logsumexp(one['lw']))
    print('Log ratios in nats, positive favors numerator. Hosts and covariance laws integrated.')
    for a,b in [('joint1','joint0'),('fixed1','fixed0'),('joint0','fixed1'),('joint1','fixed1')]:
        h=val[a]-val[b]
        gaps=np.subtract(runs[a],runs[b])
        print('%s / %s   held = %+.4f   run range [%+.4f,%+.4f]   old = %+.4f   combined = %+.4f'%
              (a,b,h,min(gaps),max(gaps),z[a]-z[b],z[a]-z[b]+h))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('measurements');p.add_argument('covariance')
    a=p.parse_args()
    run(*data(a.measurements,a.covariance),3)
