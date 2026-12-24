"""Forward projection of trial circular sky orbits into the *two* PM anomalies."""
import argparse
from pathlib import Path
import re
import numpy as np
from catalog import sources,OUT,WORK,save
from motion import endpoint,transport,residual,AU,RV
from windows import hip,hip_design,hip_check,star
from local_rv import PERIODS

MJUP=0.0009545942 # M_sun per M_Jup, approximate
MSTAR=.8

def old_scans(out):
    raw=(WORK/'hip1_iad.txt').read_text().splitlines()
    lines=[re.split(r'\s*\|\s*',s.strip()) for s in raw if re.match(r'^\s*\d+\|[FN]\|',s)]
    if len(lines)!=41: raise ValueError('Unexpected Hipparcos-1 records')
    orb=np.array([int(line[0]) for line in lines])
    data=np.array([[float(k) if k else 0. for k in line[2:]] for line in lines])
    H=data[:,:5]
    t=(H[:,0]*H[:,3]+H[:,1]*H[:,4])/np.sum(H[:,:2]**2,axis=1)
    C=np.diag(data[:,6]**2)
    for k in np.unique(orb):
        keep=np.flatnonzero(orb==k)
        if len(keep)==1: continue
        i,j=keep
        if data[i,7]!=data[j,7]: raise ValueError('Check paired FAST/NDAC correlation')
        C[i,j]=C[j,i]=data[i,6]*data[j,6]*data[i,7]
    L=np.linalg.inv(np.linalg.cholesky(C))
    op=np.linalg.pinv(L@H)@L
    b=op@data[:,5]
    save(out,'hip1_check',[dict(records=len(t),orbits=len(np.unique(orb)),
                              **dict(zip(['east','north','plx','pmra','pmdec'],b)))])
    return t,H,op

def projected(t,scan,op,periods):
    # Four columns are E*cos, N*cos, E*sin, N*sin at the DR4 epoch.
    ang=2*np.pi*t[None,:,None]/periods[:,None,None]
    return op@np.concatenate([scan*np.cos(ang),scan*np.sin(ang)],axis=2)

def jac(h,g):
    t=g.epoch-h.epoch
    H,G=[],[]
    for d in np.eye(5):
        H.append((residual(h.shift(d).v,g.v,t,RV)-residual(h.shift(-d).v,g.v,t,RV))[:4]/2)
        G.append((residual(h.v,g.shift(d).v,t,RV)-residual(h.v,g.shift(-d).v,t,RV))[:4]/2)
    return np.array(H).T,np.array(G).T

def responses(path,out=OUT,periods=PERIODS):
    hh,gg=sources()
    g=gg['DR4']
    s=star()
    # Fit 5p to motion projected at the individual CCD times.
    x=s.x[s.mask][:,[0,1,4,2,3]]
    gc=projected(s.t[s.mask],x[:,:2],np.linalg.pinv(x),periods)
    w=1./s.err[s.mask]
    gw=projected(s.t[s.mask],x[:,:2],np.linalg.pinv(w[:,None]*x)*w,periods)
    a=hip(path)
    good,_=hip_check(a,out)
    t1,x1,m1=old_scans(out)
    result={}
    for key,tab in [('Hip2',good),('Hip2_all',a),('Hip1',None),('Gaia_weighted',good)]:
        h=hh['Hip1'] if key=='Hip1' else hh['Hip2']
        JH,JG=jac(h,g)
        dt=g.epoch-h.epoch
        _,_,q=endpoint(h.v,g.v,dt)
        if tab is None:
            t,hx,op=t1,x1,m1
        else:
            t,hx=tab['EPOCH'],hip_design(tab)
            w=1./tab['SRES']
            op=np.linalg.pinv(w[:,None]*hx)*w
        # Express the same physical displacement in the local Hipparcos basis.
        dirs=hx[:,:2]@transport(h.v,g.v).T/q
        hc=projected(t-dt,dirs,op,periods)
        result[key]=JH@hc + JG@(gw if key=='Gaia_weighted' else gc)
    return result

def simulated(out,bank):
    rng=np.random.default_rng(810217)
    phase,node=rng.uniform(0,2*np.pi,(2,8192))
    u=rng.uniform(-1.,1.,len(phase))
    c,s=np.cos(phase),np.sin(phase)
    C,S=np.cos(node),np.sin(node)
    B=np.array([C*c-S*u*s,S*c+C*u*s,-C*s-S*u*c,-S*s+C*u*c])
    plx=sources()[1]['DR4'].v[2]
    rows=[]
    mats=[]
    for label,R in bank.items():
        for P,A in zip(PERIODS,R):
            # Illustrative 1 M_Jup; dark secondary, 0.8 M_sun host and circular orbit.
            total=MSTAR+MJUP
            axis=(P**2*total)**(1./3.)
            stellar=axis*MJUP/total*plx
            Y=A@B*stellar
            amp=np.linalg.norm(Y[2:],axis=0)
            ham=np.linalg.norm(Y[:2],axis=0)
            lo,mid,hi=np.quantile(amp,[.1,.5,.9])
            rows.append(dict(case=label,years=P,axis_au=axis,stellar_mas=stellar,
                             gaia_p10=lo,gaia_median=mid,gaia_p90=hi,hip_median=np.median(ham),
                             edge_K=stellar/plx*2*np.pi*1000*AU/P))
            mats.append(dict(case=label,years=P,**{f'r{i}{j}':A[i,j] for i in range(4) for j in range(4)}))
    save(out,'orbit_response',rows)
    save(out,'window_matrices',mats)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('hip_file',type=Path)
    p.add_argument('--out',type=Path,default=OUT)
    args=p.parse_args()
    simulated(args.out,responses(args.hip_file,args.out))
