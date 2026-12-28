"""Small shared utilities. Gaia identifiers are kept as strings at every join."""
from pathlib import Path
from collections import defaultdict
import numpy as np,csv,os,hashlib

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data'
R=ROOT/'results'
FIG=ROOT/'figures'
YEAR=365.25
REF=2457936.875
MS=1047.35
AU=149597870700.
C=2*np.pi
KUNIT=C*AU/(86400*YEAR*MS)

def read(path,sep=None):
    path=Path(path)
    with path.open(newline='') as f:return list(csv.DictReader(f,delimiter=sep or ('\t' if path.suffix=='.tsv' else ',')))

def by(rows,key):
    rows=list(rows)
    tab={r[key]:r for r in rows}
    assert len(tab)==len(rows)
    return tab

def groups(rows,key):
    out=defaultdict(list)
    for r in rows:out[r[key]].append(r)
    return out

def load(p):
    with np.load(p,allow_pickle=False) as d:return dict(d)

def save(p,rows):
    p=Path(p)
    rows=list(rows)
    p.parent.mkdir(exist_ok=True,parents=True)
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def rng(*tags):
    s=hashlib.sha256('|'.join(map(str,tags)).encode()).digest()[:8]
    return np.random.default_rng(int.from_bytes(s,'little'))

def number(s,default=np.nan):
    try:v=float(s)
    except (TypeError,ValueError):return default
    return v if np.isfinite(v) else default

def arr(rows,key,default=np.nan):
    return np.array([number(v.get(key),default) for v in rows])

def idx_by(labels):
    ind=np.argsort(labels,kind='stable')
    u,start,count=np.unique(labels[ind],return_counts=True,return_index=True)
    return {int(k):ind[s:s+n] for k,s,n in zip(u,start,count)}

def mad(y,axis=None):
    return np.median(np.abs(y-np.median(y,axis=axis,keepdims=True)),axis=axis)*1.482602218505602

def tdby(t):
    jd=REF+YEAR*t
    return jd-1.550519768e-8*(jd-2443144.5003725)-6.55e-5/86400

def axis(p,m,q=0.):
    return np.cbrt((p/YEAR)**2*(m+q/MS))

def period(a,m,q=0.):
    return YEAR*np.sqrt(a**3/(m+q/MS))

def rv_amp(p,m,q,e=0.,ci=0.):
    return KUNIT*q*np.sqrt((1.-ci**2)/(1.-e**2))/np.cbrt((p/YEAR)*(m+q/MS)**2)

def fromK(p,m,K,e=0.,ci=0.):
    """Mass in Jupiter masses at the given inclination from the full spectroscopic mass function."""
    y=K/KUNIT*np.sqrt((1.-e**2)/(1.-ci**2))*np.cbrt(p/YEAR)
    q=y*np.cbrt(m*m)
    for _ in range(6):
        tot=m+q/MS
        q=q-(q-y*np.cbrt(tot**2))/(1-(2/3)*y/(MS*np.cbrt(tot)))
    return q

def cos_sin(mean,e):
    """Eccentric anomaly at elliptic eccentricities through 0.98."""
    M=(mean+np.pi)%C-np.pi
    E=M+np.sign(M)*.85*e
    for j in range(9):
        step=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
        E-=step
        if j>=3 and np.max(np.abs(step))<2e-12:break
    return np.cos(E),np.sin(E)

def orbital(t,p,e,w,phase):
    """Primary star convention. M at reference, t in TDB days from that reference."""
    ca,sa=cos_sin(phase+C*t/p,e)
    u=np.cos(w);v=np.sin(w)
    b=np.sqrt(1-e*e)
    x=(ca-e)*u-b*sa*v
    y=(ca-e)*v+b*sa*u
    rv=b*(b*ca*u-sa*v)/(1-e*ca)
    return x,y,rv

def apparent(t,psi,plx,m,q,p,e,w,phase,ci,node):
    x,y,rv=orbital(t,p,e,w,phase)
    rho=axis(p,m,q)*plx*q/(MS*m+q)
    return rv_amp(p,m,q,e,ci)*rv,rho*(x*np.cos(psi-node)+y*ci*np.sin(psi-node))

def basis(a,rtol=1.e-9):
    if not a.size:return np.empty((len(a),0))
    u,s,_=np.linalg.svd(a,full_matrices=False)
    return u[:,s>max(s[0]*rtol,1e-12)]

def project(Q,x):
    return x-Q@(Q.T@x)

def qtile(z,weight=None,qs=(.16,.5,.84)):
    if weight is None:return np.quantile(z,qs)
    idx=np.argsort(z)
    w=weight[idx]
    w=w/w.sum()
    return np.interp(qs,w.cumsum()-.5*w,z[idx])

def rowsum(x,k,n):
    return np.bincount(k,weights=x,minlength=n)
