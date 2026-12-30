"""ESA Hipparcos 1997 IAD for HD 16270. Keep correlated FAST and NDAC rows.
https://hipparcos-tools.cosmos.esa.int/cgi-bin/HIPcatalogueSearch.pl?hipiId=12110
https://hipparcos-tools.cosmos.esa.int/pstex/sect2_08.pdf
"""
import numpy as np,hashlib,re,csv
from pathlib import Path
D=Path(__file__).resolve().parent/'g1048'/'data'
def extract():
    from astropy.time import Time
    raw=(D/'HIP12110.html').read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='24ca1677c2073bc5dfdce1ff84106f90ac6b22ef836ced4b0556847142dfaaf8'
    header={int(k):float(v) for k,v in re.findall(r'IH(\d)\s*:\s*([-0-9.]+)',raw.decode('latin1'))}
    assert (header[1],header[8],header[9])==(12110.,5.,54.)
    x=[]
    for line in raw.decode('latin1').splitlines():
        if not re.match(r'\s*\d+\|[NF]\|',line):continue
        a,f,u,v,p,r,s,h,w,c=[t.strip() for t in line.split('|')]
        u,v,p,r,s,h,w,c=map(float,[u,v,p,r,s,h,w,c or '0'])
        assert abs(u*u+v*v-1.)<.003 and w>0 and abs(c)<1.
        epoch=(u*r+v*s)/(u*u+v*v)
        x.append(dict(orbit=int(a),team=f,epoch=epoch,u=u,v=v,pf=p,ur=r,vr=s,resid=h,sigma=w,rho=c))
    assert len(x)==54
    dt=Time(1991.25+np.array([r['epoch'] for r in x]),format='jyear',scale='tt').tcb.jd-(2455197.5+7.5*365.25)
    # Independent partial derivatives per row set effective times. Retain no
    # spurious phase information from rounding differences within an orbit.
    g=np.array([r['orbit'] for r in x])
    for i,a in enumerate(x):
        a['t']=np.mean(dt[g==g[i]])
        a['dt']=a['t']-dt[i]
    with open(D/'hip.csv','w') as f:
        q=csv.DictWriter(f,list(x[0]));q.writeheader();q.writerows(x)
def hip(pi):
    with open(D/'hip.csv') as f:r=list(csv.DictReader(f))
    c=lambda k:np.array([float(a[k]) for a in r])
    u,v,y,pf,s,t=c('u'),c('v'),c('resid'),c('pf'),c('sigma'),c('t')
    X=np.column_stack([u,v,c('ur'),c('vr')])
    C=np.diag(s*s);g=c('orbit')
    for i in np.unique(g):
        j=np.where(g==i)[0]
        if len(j)==1:continue
        assert len(j)==2 and r[j[0]]['team']!=r[j[1]]['team'] and np.ptp(c('rho')[j])==0.
        C[j[0],j[1]]=C[j[1],j[0]]=np.prod(s[j])*c('rho')[j[0]]
    return dict(name='Hip',k=0,t=t,u=u,v=v,x=X,y=y-pf*(pi-47.04),pf=pf,d=C,g=np.zeros_like(C),jitter=None)
if __name__=='__main__':
    extract()
    b=hip(47.04);X=np.c_[b['x'],b['pf']]
    N=np.linalg.inv(b['d']);V=np.linalg.inv(X.T@N@X)
    dx=V@X.T@N@b['y'];sig=np.sqrt(V.diagonal())
    with open(D/'hip.csv') as f:dt=[abs(float(r['dt'])) for r in csv.DictReader(f)]
    print('54 abscissae',len(np.unique(b['t'])),'orbits',max(dt),'d',dx,sig)
    assert len(dt)==54 and abs(sig[-1]-1.04)<.10 and np.max(abs(dx)/sig)<.2
