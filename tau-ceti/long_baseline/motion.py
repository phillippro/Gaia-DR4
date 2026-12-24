"""Two-epoch space motion. Angles are degrees, astrometry mas and mas/yr."""
from dataclasses import dataclass
import numpy as np
from scipy.stats import chi2

AU=4.740470463533349 # km/s per au/Julian yr
RAD=180/np.pi*3600000. # mas per radian
RV=-16.597
EPOCH=1991.25
KEYS=['ra','dec','parallax','pmra','pmdec']

def basis(ra,dec):
    a,d=np.deg2rad([ra,dec])
    c,s=np.cos(a),np.sin(a)
    u,v=np.cos(d),np.sin(d)
    return np.array([[c*u,s*u,v],[-s,c,0.],[-c*v,-s*v,u]])


def pack(sig,lower):
    r=np.eye(5)
    r[np.tril_indices(5,-1)]=lower
    r+=np.tril(r,-1).T
    return r*np.outer(sig,sig)

@dataclass
class Source:
    v: np.ndarray
    cov: np.ndarray
    epoch: float

    def __post_init__(self):
        if not np.isfinite(self.v).all() or not np.isfinite(self.cov).all():
            raise ValueError('Missing astrometric input')
        np.linalg.cholesky(self.cov)

    def shift(self,delta):
        # Position increments in tangent-plane mas. Never divide a proper motion by cos(dec).
        v=self.v+np.asarray(delta)/[3.6e6*np.cos(np.deg2rad(self.v[1])),3.6e6,1.,1.,1.]
        return Source(v,self.cov,self.epoch)


def gaia(row):
    s=[float(row[k+'_error']) for k in KEYS]
    r=[float(row[KEYS[j]+'_'+KEYS[i]+'_corr']) for i in range(5) for j in range(i)]
    return Source(np.array([row[k] for k in KEYS],float),pack(s,r),float(row['ref_epoch']))


def hip1(row):
    names=['RAICRS','DEICRS','Plx','pmRA','pmDE']
    s=[float(row['e_'+k]) for k in names]
    cols='DE:RA Plx:RA Plx:DE pmRA:RA pmRA:DE pmRA:Plx pmDE:RA pmDE:DE pmDE:Plx pmDE:pmRA'.split()
    return Source(np.array([row[k] for k in names],float),pack(s,[float(row[k]) for k in cols]),EPOCH)


def hip2(row,conservative=False):
    # Michalik et al. (2014) Appendix B, CDS version of the Hipparcos-2 weights.
    if int(row['sn'])%10!=5:
        raise ValueError('Expected a five-parameter Hipparcos solution')
    v=np.array([row[k] for k in ('ra','dec','plx','pm_ra','pm_de')],float)
    sig=np.array([row[k] for k in ('e_ra_rad','e_de_rad','e_plx','e_pm_ra','e_pm_de')],float)
    nu=float(row['ntr'])-5
    u=(1-2/(9*nu)+float(row['f2'])*np.sqrt(2/(9*nu)))**1.5
    w=np.zeros((5,5))
    w[np.tril_indices(5)]=[float(row['u'+str(i)]) for i in range(1,16)]
    w[np.diag_indices(5)]*=u/sig
    z=np.linalg.inv(w.T)
    cov=z@z.T
    if conservative:
        cov*=max(1.,u)**2
    else:
        # Preserve reported errors and use the reconstructed correlations.
        k=sig/np.sqrt(np.diag(cov))
        cov*=np.outer(k,k)
    return Source(v,cov,EPOCH)


def legacy(src,jitter=0.):
    # Reproduce the local Oct 2026 agatha_auto convention. Not a DR4 calibration.
    out=src
    for eps,spin,z,dt in [([0,0,0],[.126,-.185,-.076],.089,-23.75),
                          ([.008,.015,0],[0,0,0],0,-5.015),
                          ([.226,.327,.168],[.022,.065,-.016],0,-4.015)]:
        m=rotation(out.v)
        out=out.shift(np.r_[m@(np.asarray(eps)+dt*np.asarray(spin)),-z,m@spin])
    return Source(out.v,out.cov+jitter**2*np.eye(5),src.epoch)


def rotation(v):
    # Components of omega cross radial unit vector in east and north.
    _,e,n=basis(*v[:2])
    return np.array([n,-e])


def endpoint(h,g,t,rv=RV):
    """Proper motions of the chord at both ends for radial speed rv at Gaia.

    Distances are in units of the Gaia distance. D_H/D_G is fixed by
    r_H dot n_G = 1 - T * v_rad / D_G. This accounts for perspective
    and the changing equatorial basis without subtracting wrapped RAs.
    """
    bh,bg=basis(*h[:2]),basis(*g[:2])
    q=(1.-t*rv*g[2]/(AU*RAD))/(bh[0]@bg[0])
    if q<=0: raise ValueError('Inconsistent positions or velocity')
    chord=(bg[0]-q*bh[0])*(RAD/t)
    return bh[1:]@chord/q, bg[1:]@chord, q


def transport(h,g):
    """Parallel transport east/north components from Hipparcos to Gaia."""
    bh,bg=basis(*h[:2]),basis(*g[:2])
    c=bh[1:]-np.outer(bh[1:]@bg[0],(bh[0]+bg[0])/(1.+bh[0]@bg[0]))
    return bg[1:]@c.T


def residual(h,g,dt,rv):
    ph,pg,q=endpoint(h,g,dt,rv)
    return np.r_[transport(h,g)@(h[3:]-ph),g[3:]-pg,g[2]-q*h[2]]


def compare(h,g,rv=RV,srv=0.):
    dt=g.epoch-h.epoch
    if dt<=0: raise ValueError('Catalogues in reverse order')
    r=residual(h.v,g.v,dt,rv)
    # Central differences of the full residual including shared position errors.
    mat=np.empty((5,11))
    for j,d in enumerate(np.eye(5)):
        a,b=h.shift(d).v,h.shift(-d).v
        mat[:,j]=(residual(a,g.v,dt,rv)-residual(b,g.v,dt,rv))/2
        a,b=g.shift(d).v,g.shift(-d).v
        mat[:,5+j]=(residual(h.v,a,dt,rv)-residual(h.v,b,dt,rv))/2
    mat[:,-1]=(residual(h.v,g.v,dt,rv+1)-residual(h.v,g.v,dt,rv-1))/2
    c=mat[:,:5]@h.cov@mat[:,:5].T + mat[:,5:10]@g.cov@mat[:,5:10].T
    c+=np.outer(mat[:,-1],mat[:,-1])*srv**2
    return r,c


def stats(r,c):
    q=float(r@np.linalg.solve(c,r))
    err=np.sqrt(np.diag(c))
    return dict(east=r[0],north=r[1],sigma_e=err[0],sigma_n=err[1],
                corr=c[0,1]/err.prod(),amplitude=np.linalg.norm(r),
                chi2=q,p=chi2.sf(q,2))


def constant_accel(r,c,dt):
    # For a constant sky acceleration the endpoint departures are +/- a*dt/2.
    v=r[:4]
    w=np.linalg.inv(c[:4,:4])
    M=dt/2*np.vstack([-np.eye(2),np.eye(2)])
    V=np.linalg.inv(M.T@w@M)
    a=V@M.T@w@v
    e=v-M@a
    q=float(e@w@e)
    return dict(**stats(a,V),unexplained_chi2=q,unexplained_p=chi2.sf(q,2),
                constant_motion_chi2=float(v@w@v),constant_motion_p=chi2.sf(v@w@v,4))
