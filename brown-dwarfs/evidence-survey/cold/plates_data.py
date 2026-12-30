"""Bring all optical positions into the tangent planes used in the Gaia fits.

B on the J1316 detector is expressed relative to the B source. The
other two B likelihoods use A's tangent plane. Rotate positions and
covariances accordingly. No catalogue position or proper motion enters
a second time as a data point.
"""
from select_list import *
from types import SimpleNamespace
from scipy.linalg import block_diag
from scipy.special import logsumexp
from collections import Counter
import numpy as np
F=P/'field'/'clocks'
SETTINGS={
 # Multipliers of the formal plus plate uncertainty, then random
 # effects (mas) by night, filter, all filters, and differential colour.
 'reference':(1.32,6.,8.,12.,8.),
 'formal':(1.,0.,0.,0.,0.),
 'wide':(1.6,12.,15.,20.,15.),
 'red':(1.32,6.,8.,12.,8.),
 'early':(1.32,6.,8.,12.,8.),
 'late':(1.32,6.,8.,12.,8.)}
def frame(ra,dec):
    a,b=np.deg2rad([float(ra),float(dec)])
    c,s,x,y=np.cos(a),np.sin(a),np.cos(b),np.sin(b)
    return np.array([[-s,c,0.],[-c*y,-s*y,x],[c*x,s*x,y]])
def plate(key,mode):
    src=F if key=='w30'else F/'deep'
    raw=sorted([r for r in rd(src/'corrected.csv')if r['key']==key],key=lambda r:float(r['mjd']))
    assert len(raw)=={'w23':37,'w30':44,'w33':52}[key]
    midway=np.median([np.floor(float(r['mjd']))for r in raw])
    if mode=='red':raw=[r for r in raw if r['band']in 'zy']
    if mode=='early':raw=[r for r in raw if int(float(r['mjd']))<=midway]
    if mode=='late':raw=[r for r in raw if int(float(r['mjd']))>midway]
    n=len(raw)
    label=lambda k:np.array([r[k]for r in raw])
    col=lambda k:label(k).astype(float)
    assert n>=8 and len(set(label('im')))==n
    scale,night,width,globalerr,slope=SETTINGS[mode]
    q=next(t for t in rd(P/'targets.csv')if t['key']==key)
    frames={r['id']:frame(r['ra0'],r['dec0'])for r in rd(F/'centres.csv')}
    A=frames[q['a_id']];B=frames[q['b_id']]
    ref=B if key=='w33'else A
    assert set(label('id'))=={q['b_id']}
    mas=180.*3600000./np.pi
    RA,Dec=np.deg2rad([col('ra'),col('dec')])
    pts=np.c_[np.cos(RA)*np.cos(Dec),np.sin(RA)*np.cos(Dec),np.sin(Dec)]
    def tangent(m):
        z=pts@m.T
        return mas*z[:,:2]/z[:,2,None]
    R=ref[:2]@B[:2].T
    off=np.c_[col('de'),col('dn')]
    old=np.c_[col('east0'),col('north0')]
    test=np.max(abs(tangent(A)-off-old))
    assert test<1.e-5,test
    x=tangent(ref)-off@R.T
    # The old arrays record observer parallax in A's frame. The frame
    # rotation changes B's factors very slightly. Read the direct B
    # factors calculated from the same observation time when available.
    oldpf=np.c_[col('pfE'),col('pfN')]
    pf=oldpf.copy();para=0.
    if key=='w33':
        ephemeris={r['im']:r for r in rd(F/'pfB.csv')}
        pf=np.array([[float(ephemeris[r['im']][k])for k in ('E','N')]for r in raw])
        para=np.max(abs(oldpf-pf));assert para<.0005
    t=col('t')/365.25
    nightid=np.floor(col('mjd'))
    v=np.c_[col('ze'),col('zn')]@R.T
    I=block_diag(*([np.eye(2)]*n))
    V=np.zeros_like(I)
    for j,r in enumerate(raw):
        A0=np.array([[float(r['var_e']),float(r['cov'])],[float(r['cov']),float(r['var_n'])]])
        A0+=float(r['noise'])**2*np.eye(2)
        V[2*j:2*j+2,2*j:2*j+2]=R@A0@R.T
    ids,K=np.unique(label('band'),return_inverse=True);K=K.ravel()
    U=np.eye(len(ids))[K];night_terms=nightid[:,None]==nightid
    group=U@U.T
    color=(v[:,:,None]*U[:,None,:]).reshape(2*n,-1)
    W=scale**2*V+np.kron(night**2*night_terms+width**2*group+globalerr**2,np.eye(2))+slope**2*(color@color.T)
    L=np.linalg.cholesky(W)
    H=np.linalg.inv(L)
    err=np.abs(H@W@H.T-I).max();assert err<2.e-8
    X=np.zeros((2*n,6))
    X[::2,0]=1.;X[1::2,1]=1.;X[::2,2]=t;X[1::2,3]=t;X[:,5]=pf.ravel()
    return SimpleNamespace(n=n,obs=x.ravel(),C=W,H=H,K=H.T@H,X=X,t=t,pf=pf,U=U,night=nightid,
           rows=raw,mode=mode,key=key,band=ids,logdet=2.*np.sum(np.log(L.diagonal())),test=test,
           meta=dict(n=n,colors=len(ids),nights=len(set(nightid)),first=min(t),last=max(t),Ccheck=err,frame=test,pf_test=para,
                scale=scale,night=night,band=width,field=globalerr,dcr=slope))
def generate():
    from astropy.time import Time
    from astropy.coordinates import get_body_barycentric
    from astropy import units as u
    h=[r for r in rd(F/'deep/corrected.csv')if r['key']=='w33']
    a=next(r for r in rd(P/'targets.csv')if r['key']=='w33')
    c=next(r for r in rd(F/'centres.csv')if r['id']==a['b_id'])
    B=frame(c['ra0'],c['dec0'])
    d=Time(np.array([float(r['mjd']) for r in h]),format='mjd',scale='utc')
    sun=get_body_barycentric('earth',d,ephemeris='builtin').xyz.to_value(u.au).T
    pf=-sun@B[:2].T
    save(F/'pfB.csv',[dict(im=r['im'],mjd=r['mjd'],E=u,N=v)for r,(u,v)in zip(h,pf)])
    data=[]
    for k in ('w23','w30','w33'):
        for s in SETTINGS:
            p=plate(k,s)
            data.append(dict(key=k,mode=s,**p.meta))
            if s=='reference':print(k,p.n,np.median(p.obs.reshape(-1,2),0),dict(Counter(r['band']for r in p.rows)))
    save(F/'settings.csv',data)
if __name__=='__main__':generate()
