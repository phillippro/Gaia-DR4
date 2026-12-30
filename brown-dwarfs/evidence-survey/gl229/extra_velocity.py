"""Predict the October 2024 CRIRES+ line velocities from existing Gl 229 fits.

The held-out observations are the four combined B spectra from eight raw
exposures. Exclude them from the template and the orbit. Phase observations
continue through February 2025. Predictions are conditional on those data.
A relative line speed at each date plus the *change* of a fixed linear
combination of the two speeds eliminate an unknown common zero point.
The procedure is a predictive check. It does not refit the observed spectra
as if they provided additional independent published velocities.
"""
import common_error as cm
import bridge_pair as bp
from types import SimpleNamespace
from phase_orbit import read,D,R,write
import numpy as np
from scipy.special import logsumexp
from pathlib import Path
import sys
f0=.473
def acquire(kind,mode,rep,sat,it,n):
    bp.exact()
    row=read(R/('cm_%s_%d_%d_%d_%d.csv'%(kind,mode,rep,sat,it)))
    x0,=[r for r in row if r['variant']=='half300']
    a,Z=cm.group(None,kind,mode,rep,sat,it)
    idx=a['sel'];x=a['x'];v=a['v'];g=a['cm'];mask=np.ones(7,bool)
    s0=cm.velocity(x,v,g,0.,mask);s300=cm.velocity(x,v,g,300.,mask)
    d=np.where(a['origin']==0,s0,s300)
    y,_=cm.integrals(x,v,g,d,mask,n=26)[300]
    wt=a['log']+y;L=logsumexp(wt)
    assert abs(L-float(x0['ln']))<1.e-7 and abs(Z-float(x0['baseZ']))<1.e-7
    w=np.exp(wt-L)
    rng=np.random.default_rng(862781+100*rep+10*mode+it+sat*1000)
    take=bp.dy.resamp(w,n,rng)
    u,back=np.unique(take,return_inverse=True)
    loc=np.zeros(len(a['x']),dtype=int)
    for tag in (0,1):
        keep=a['origin']==tag
        loc[keep]=np.arange(keep.sum())
    X=None
    for tag,key in enumerate([kind,'shared' if kind=='base' else kind+'_shared']):
        keep=a['origin'][u]==tag
        if not keep.any():continue
        name=cm.name(key,mode,rep,sat,it)
        with np.load(cm.saved/('hist_'+name+'.npz')) as hist:original=hist['idx'][loc[u[keep]]]
        with np.load(cm.saved/(name+'.npz')) as dt:
            if X is None:X=np.zeros((len(u),dt['X'].shape[1]))
            X[keep]=dt['X'][original]
            np.testing.assert_array_equal(dt['sel'][original],idx[u[keep]])
            np.testing.assert_array_equal(dt['theta'][original],x[u[keep]])
    return {k:z[u] for k,z in a.items()},X,np.asarray(back).reshape(-1),x0

def simulate(kind,mode,rep,sat,it,n):
    a,X,back,row=acquire(kind,mode,rep,sat,it,n)
    extra=read(D/'clock_extra.csv')
    assert [int(r['epoch']) for r in extra]==[7]*4+[8]*4
    t=np.array([float(r['bjd_mjd']) for r in extra]);dt=np.array([float(r['nominal']) for r in extra])
    wide=bp.dy.Model(bp.K)
    h=bp.dy.HOSTS[mode]
    ot=np.r_[bp.tr,t]
    V=bp.dy.predict(wide,X,h,ot)[2][:,:,2]
    np.testing.assert_allclose(V[:,:7],a['wide'],atol=1.e-5,rtol=1.e-10)
    # Integrate with the same orbit, retaining all training dates. Extra
    # integrator stops can change roundoff. Check original predictions again.
    cp=bp.model(kind if kind in bp.kinds else 'base')
    dates=bp.prep(SimpleNamespace(allt=np.r_[cp.t,ot],nt=cp.nt))
    y=[];e=[]
    for i,(x,plx,tot,o) in enumerate(zip(a['x'],a['plx'],a['total'],a['sat'])):
        state=bp.snapshot(o,tot,wide.ref) if sat else None
        _,rv,g=bp.observed(dates,x,plx,tot,state,V[i])
        e.append(max(max(abs(rv[:7]-a['v'][i])),max(abs(g[:7]-a['cm'][i]))))
        v=rv[7:]*.001
        mean=g[7:]*.001+(f0-x[7])*v
        diff=v.reshape(2,4).mean(1)
        change=np.diff(mean.reshape(2,4).mean(1))[0]
        raw=np.diff((g[7:]*.001).reshape(2,4).mean(1))[0]
        spread=max(np.ptp((v-dt).reshape(2,2,2).mean(2),axis=1))
        y.append([*diff,change,raw,spread])
    y=np.array(y)[back]
    assert max(e)<.2,(max(e),kind,mode,rep,sat,it)
    assert np.isfinite(y).all()
    desc=dict(kind=kind,mode=mode,rep=rep,sat=sat,it=it,draws=n,unique=len(X),
       n_parent=len(set(a['sel'])),training_error=max(e),lnZ=float(row['ln'])+float(row['baseZ']),
       ess_train=float(row['ess_wide']),peak_train=float(row['maxwide']))
    notes=dict(desc,sign_match=np.mean((y[:,0]>0.)&(y[:,1]<0.)))
    for k,b in zip(['D7','D8','delta','barychange','intravisit'],y.T):
        for suf,val in zip(['05','16','50','84','95'],np.quantile(b,[.05,.16,.5,.84,.95])):notes[k+suf]=val
    print(notes,flush=True)
    return desc,notes,y,a['sel'][back]

def line_stats(idx):
    # Independent absolute zero points for the spectral template and
    # the published pairs. Calibration alternatives are never multiplied.
    late=read(D/('late_lines_%02d.csv'%idx))
    assert [int(x['epoch']) for x in late]==[7,8]
    steady=read(D/('joint_%02d.csv'%idx))[:7]
    pub=read(D/'rv_precision.csv')
    band=int(late[0]['band']);cal=late[0]['calibration']
    control=read(D/('control_%d.csv'%(2*['mixed','standard','common','local'].index(cal)+band)))
    shifts=np.array([float(x['v']) for x in control if x['ref']=='7' and x['epoch']=='8'])
    assert len(shifts)==6
    path=dict(design=idx,band=band,template=late[0]['label'],calibration=cal,drift=np.median(shifts),
              drift_MAD=np.median(abs(shifts-np.median(shifts))))
    # Empirical scatter from 7 training dates relative to published
    # velocities. Keep this diagnostic conservative. These are not
    # additional independent velocities or calibrated standard deviations.
    delta=np.array([float(x['drel']) for x in steady])-.001*np.array([float(x['Bb'])-float(x['Ba']) for x in pub])
    mid=np.array([float(x['common']) for x in steady])-.001*np.array([(1.-f0)*float(x['Ba'])+f0*float(x['Bb']) for x in pub])
    path.update(train_relative=np.sqrt(np.mean(delta**2)),train_common=np.std(mid,ddof=1))
    obs=np.array([float(x['relative']) for x in late]+[float(late[1]['common'])-float(late[0]['common'])])
    path.update(meas7=obs[0],meas8=obs[1],meas_delta=obs[2])
    C=np.zeros((3,3));floors=np.zeros(3)
    for k,q in enumerate(late):
        C[k,k]=float(q['sigma_relative'])**2
        C[2,2]+=float(q['sigma_common'])**2
        C[k,2]=C[2,k]=(2*k-1)*float(q['cov'])
        floors[k]=float(q['nod_relative'])**2
        floors[2]+=float(q['nod_common'])**2
    assert np.linalg.eigvalsh(C).min()>0
    for typ in ['floor200','floor500','floor1000','empirical']:
        if typ=='empirical':
            a,b=max(.2,path['train_relative']),max(.2,path['train_common'])
        else:a=b=float(typ[5:])*.001
        W=C+np.diag(np.maximum(floors,[a*a,a*a,2.*b*b]))
        for corr in [0,1]:
            o=obs.copy();o[2]-=corr*path['drift']
            yield dict(**path,noise=typ,correction=corr,s7=W[0,0]**.5,s8=W[1,1]**.5,sdelta=W[2,2]**.5),o,W
def evaluate(y,ids,meta,data):
    d,o,C=data
    r=y[:,:3]-o
    out=[]
    for variant,k in [('all',(0,1,2)),('separation',(0,1)),('change',(2,))]:
        if variant=='separation' and d['correction']:continue
        z=r[:,list(k)]
        A=C[np.ix_(k,k)]
        g=np.linalg.inv(A)
        ell=-.5*(np.einsum('ni,ij,nj->n',z,g,z)+np.linalg.slogdet(2.*np.pi*A)[1])
        val=logsumexp(ell)-np.log(len(ell))
        test=abs(np.diff([logsumexp(x)-np.log(len(x)) for x in np.split(ell,2)]))[0]
        W=np.exp(ell-logsumexp(ell));q=np.bincount(ids,weights=W)
        out.append(dict(**meta,**d,vector=variant,log_density=val,split=test,ess=1./(q@q),peak=max(q),
           delta_chi=np.min(np.einsum('ni,ij,nj->n',z,g,z))))
    return out
def run(option,i,it,r,n):
    mode,b=divmod(i,2);k,rep=divmod(mode//2,r);mode%=2
    name=option.split(',')[k];meta,notes,draw,parents=simulate(name,mode,rep,b,it,n)
    out=[]
    for index in [0,1,3,23,4,12,9,15,10,14,11,13,16,17,42,45,48,51,54,57]:
        for data in line_stats(index):out+=evaluate(draw,parents,meta,data)
    assert len(out)==400
    if it<4:
        print('Validation only, previous draws',len(draw),len(out));return
    tag='%s_%d_%d_%d_%d'%(name,mode,rep,b,it)
    write('october_pred_'+tag,[notes]);write('october_lines_'+tag,out)
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))

