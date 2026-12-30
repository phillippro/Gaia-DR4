"""Calibrate a synthetic-template line estimator with an empirical donor.

Keep the synthetic measurements and uncertainties fixed. Learn a mapping
of actual perturbations in the spectrum to their three measured parameters.
The empirical velocities are NEVER used as a second velocity observation.
Compare only cases with identical input and calibration rules.
"""
from template_gain import *
from held_template import predict,valid
from profile_cross import data
from scipy.stats import chi2
from functools import lru_cache

def unseen(h):
    """Only use profiles learned without this season to inject a response."""
    days,se,big,ix,season=data(h,.90)
    z=np.load(F/f'pixels_{h:02d}.npz')
    xx=z['x'].astype(float)+C*np.log(z['wl'])+C*np.log1p(z['berv']/C)[:,None]
    out={}
    for g in np.unique(season[days]):
        keep=season[days]!=g
        if sum(keep)<8:continue
        a=big[season[ix]!=g].copy()
        a[:,0]=np.searchsorted(days[keep],ix[season[ix]!=g])
        off=15.-min(a[:,1]);a[:,1]+=off
        t=solve((days[keep],se[keep],a),training=True)
        if not t or t[0]['max_dv']>.01 or t[0]['max_sd']>=2.:continue
        t=t[1]
        for k in days[~keep]:
            assert k not in t['ix']
            j=list(z['ix']).index(k)
            q=prepare(np.vstack([z['wl']*np.exp(z['x'][j].astype(float)/C),z['data'][j].astype(float)]),z['berv'][j],.90)
            use=(q[2]>0)&(np.arange(len(q[2]))>=10)&(np.arange(len(q[2]))<len(q[2])-10)
            r=big[ix==k].copy()
            orig=xx[j][use]-VREF
            assert np.ptp(r[:,1]-orig)<2.e-7
            np.testing.assert_allclose(q[1][use],r[:,2],atol=1.e-10)
            r[:,1]+=off;some=valid(t,r)
            if len(some)<180:continue
            try:p=predict(t,some)[0]
            except ValueError:continue
            x=r[:,1]+t['shiftgrid']-p[0]
            good=(x>10.+2.*t['step'])&(x<(len(t['spectrum'])-3)*t['step']-10.)
            if sum(good)<180:continue
            x=x[good];amp=1.+p[1]
            flux=lambda d:amp*surface(t,x+d)[2]
            B=np.column_stack([amp*surface(t,x)[3]]+list(kernels(flux,5.)))
            fv=z['data'][j,0].astype(float)[use]/z['data'][j,3].astype(float)[use]
            cont=fv/(1.+r[:,2])
            assert np.min(cont)>.39 and np.max(cont)<2.01
            out[k]=orig[good],cont[good,None]*B
    return out

def evaluate(tag,method,key,val,m,V,R,cal,seg,G,Q,T,extra):
    # Observation order is (velocity,even,odd) per segment exposure.
    # Parameter order is 21 velocity, 21 even, 21 odd contrasts, then
    # independent offsets of the three coordinates in every segment.
    n=len(seg);u=len(Q);ng=G.shape[1];sz=3*u
    if key=='base':
        R=np.tile(np.eye(3),(n,1,1))
    elif key=='median':
        for k in np.unique(seg):R[seg==k]=np.median(R[seg==k],axis=0)
    elif key=='shared':
        R[:]=np.median(R,axis=0)
    elif key=='indiv':pass
    else:raise KeyError(key)
    A=np.einsum('ijk,il->ijkl',R,G).reshape(3*n,sz)
    S=np.kron(bg.groups(seg),np.eye(3))
    X=np.column_stack([A,S])
    L=(np.eye(n)[:,None,:]*R[:,:,0,None]).reshape(3*n,n)
    V=V+L@cal@L.T
    fac=cho_factor(symmetric(V))
    Z=cho_solve(fac,X).T
    P=symmetric(Z@X)
    t=Z[:sz]-P[:sz,sz:]@inverse(P[sz:,sz:])@Z[sz:]
    J=symmetric(t@A);b=t@m;raw=inverse(J)
    B=raw@t;allx=raw@b
    est=np.linalg.solve(P,Z@m);res=m-X@est
    assert np.max(abs(B@X-np.eye(sz,len(P))))<2.e-7
    np.testing.assert_allclose(B@V@B.T,raw,atol=1.e-7)
    np.testing.assert_allclose(est[:sz],allx,atol=1.e-7)
    shape=allx[u:];H0=inverse(raw[u:,u:]);H1=inverse(raw[2*u:,2*u:])
    chi=shape@H0@shape;odd=allx[2*u:]@H1@allx[2*u:]
    nd=len(res)-len(P)
    C0=J.copy();C0[u:,u:]+=np.eye(2*u)/.75**2
    sigma=inverse(C0);post=sigma@b
    ln=.5*(post[u:]@H0@shape-np.linalg.slogdet(np.eye(2*u)+.75**2*H0)[1])
    Cvel=Q.T@sigma[:u,:u]@Q
    base=np.load(H/'fit_d50_s075.npz')
    tgt=base['v'].reshape(3,u)@Q
    rigid=np.load(H/'fit_standard.npz')['vel']
    shifts=post.reshape(3,u)@Q
    mean=np.median(R,axis=0)
    tests={}
    for name,response in extra.items():
        study=np.einsum('ijk,il->ijkl',response,G).reshape(3*n,sz)
        response=B@study
        for i,s in [(0,'v'),(2,'o')]:
            for j,k in [(0,'v'),(2,'o')]:
                sub=response[i*u:(i+1)*u,j*u:(j+1)*u]
                tests[name+s+k]=np.trace(sub)/u
                tests[name+'rms_'+s+k]=np.linalg.norm(sub)/np.sqrt(u)
    tagname=tag+method+key
    obs=bg.read(D/'epochs.csv')
    time=bg.col([obs[i] for i in T],'bjd')
    np.savez_compressed(H/f'fit_{tagname}.npz',T=T,Q=Q,v=post,C=sigma,time=time,
        vel=shifts[0]*1.e3,cov=(Cvel+np.mean(np.diag(sigma[:u,:u]))/len(T))*1.e6,
        cols=[5,6],M=C0,b=b,real=J,sd=.75)
    r=lambda a,b:np.corrcoef(a,b)[0,1]
    return dict(case=tagname,tag=tag,method=method,combine=key,segments=S.shape[1]//3,n=n,
        chi=res@cho_solve(fac,res),df=nd,v_v=mean[0,0],v_o=mean[0,2],o_o=mean[2,2],o_v=mean[2,0],
        shape_chi=chi,odd_chi=odd,odd_p=chi2.sf(odd,u),ln_shape=ln,
        med_v_sd=np.median(np.sqrt(np.diag(Cvel))),med_odd_sd=np.median(np.sqrt(np.diag(raw)[2*u:])),
        corr_vel_odd=r(shifts[0],shifts[2]),corr_ref_odd=r(rigid,shifts[2]),corr_odd=r(tgt[2],shifts[2]),
        corr_vel=r(tgt[0],shifts[0]),rms_odd=np.std(shifts[2]),**tests)


def run(tag,temp,cut,func):
    sets=[];reject=[]
    for h in eligible():
        d=test(h,temp,cut,func);a=[]
        for row in d:
            k,y,v,z,u=row
            # Gaps at the edges of a training template can make it
            # impossible to probe the response of a particular exposure.
            if (not np.isfinite(u).all() or
                min(k['velocity_coverage'],k['odd_coverage'])<.90):
                reject.append(k);continue
            a.append(row)
        print(h,len(d),len(a),flush=True)
        if len(a)>=7:sets+=a
    led,m,V,lin,fd=zip(*sets)
    bg.save(H/f'gain_{tag}_measurements.csv',led)
    if reject:bg.save(H/f'gain_{tag}_excluded.csv',reject)
    n=len(led);m=np.asarray(m).ravel();V=block_diag(*V)
    ix=bg.col(led,'ix').astype(int);h=bg.col(led,'h').astype(int);se=bg.col(led,'se')
    T=np.unique(ix);assert len(T)==22 and np.min(np.bincount(ix)[T])>=3
    Q=helmert(len(T));u=len(Q)
    G=np.eye(len(T))[np.searchsorted(T,ix)]@Q.T
    cal=np.diag((se*.55)**2)
    for sd,k in [(.060,3*ix+h%3),(.045,7*ix+h//3)]:
        M=sd*bg.groups(k);cal+=M@M.T
    res=[]
    extra={'diff':np.array(fd)[:,1:,:],'tangent':np.array(lin)[:,1:,:]}
    for method,z in extra.items():
        for key in (['base','indiv','median','shared'] if method=='diff' else ['indiv','median']):
            r=evaluate(tag,method,key,led,m,V,z.copy(),cal,h,G,Q,T,extra)
            res.append(r)
            print(r['case'],r['odd_chi'],r['corr_ref_odd'],r['ln_shape'],flush=True)
    bg.save(H/f'gain_{tag}_tests.csv',res)
    if tag=='all18' and n==len(bg.read(H/'synth_ext_detail.csv')):
        p=np.load(H/'fit_ext_wide.npz')
        q=np.load(H/'fit_all18diffbase.npz')
        for k in ['v','b','M','C','time']:
            np.testing.assert_allclose(p[k],q[k],atol=1.e-6)
if __name__=='__main__':
    run(*[('out18',1800,.90,unseen),('all18',1800,.90,source),
          ('out17',1700,.90,unseen),('out19',1900,.90,unseen),('outDry',1800,.97,unseen)][int(sys.argv[1])])
