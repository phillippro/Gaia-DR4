"""Test line shapes on identical CD-35 2722 pixels in one Gaussian model.

Keep the stationary target spectrum and translate all features in common.
Use the broadened theoretical spectrum only to define changes of shape.
This holds the exposure, weights, zero points, static template mismatch,
calibration subspace and physical definition of translation fixed. Only
the direction of time-dependent changes is allowed to differ.
"""
from profile_merge import *
import profile_segments as ps
from synthetic import tpl,VREF
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
from unittest.mock import patch
OUT=H/'common_pixels'
plan=dict(bt18=(1800,9.6),bt17=(1700,9.6),bt19=(1900,9.6),rot8=(1800,8.),rot11=(1800,11.))
names=['velocity','width','odd','theory_v','theory_width','theory_odd','test35']
def coordinate(h,group):
    # Recover the constant offset of the relative spline coordinate
    # to the barycentric velocity scale used in the BT template.
    days,_,A=group
    with np.load(F/f'pixels_{h:02d}.npz') as z:
        ii=z['ix'];x=z['x'].astype(float)
        lam=z['wl']*np.exp(x/C);y=z['data'].astype(float);v=z['berv']
    diff=[]
    for k,i in enumerate(days):
        j,=np.where(ii==i)[0]
        pos,f,w=ps.prepare(np.vstack([lam[j],y[j]]),v[j],.90)
        test=(w>0)&(np.arange(len(w))>=10)&(np.arange(len(w))<len(w)-10)
        r=A[A[:,0]==k]
        np.testing.assert_allclose(r[:,2:4],np.c_[f[test],w[test]],atol=1.e-8,rtol=1.e-10)
        diff.append(pos[test]-VREF-r[:,1])
    diff=np.concatenate(diff)
    assert np.ptp(diff)<1.e-7
    return np.median(diff)
def project(x,y,w,t):
    # Obtain one displacement and scale for the whole segment. Register
    # against the time-independent spline, never against nightly residuals.
    f=t(x)
    a=np.average(f,weights=w);b=np.average(y,weights=w)
    q=(w*(f-a))@(y-b)
    p=w@((f-a)**2);m=w@((y-b)**2)
    return q/np.sqrt(p*m),q/p
def one(h,keys):
    g=pixels(h,.90);meta,y=solve(g,training='profiles')
    fixed=coordinate(h,g)
    pos=y['Xstar']+fixed-y['shiftgrid'];idx=y['idx']
    S=y['spectrum'];U,W,_=operator(y['Xstar'],y['step'],len(S))
    ref=np.einsum('ij,ij->i',S[U],W)
    old=directions(y,y['Xstar'],idx)
    w=y['weights'];rows=[]
    with np.load(H/f'block_{h:02d}.npz') as z:
        refset=dict(z)
    for label in keys:
        temp,rot=plan[label];s=tpl(temp,vsini=rot)
        fun=lambda dv:-project(pos-dv,ref,w,s)[0]
        shift=minimize_scalar(fun,method='bounded',bounds=(-6.,6.),options={'xatol':.00001}).x
        x=pos-shift;corr,amp=project(x,ref,w,s)
        assert corr>0 and amp>0 and np.isfinite(s(x)).all()
        a=amp*y['amp'][idx]
        new=np.column_stack([-a*s(x,1),*kernels(lambda d:a*s(x+d),5.)])
        M=np.column_stack([old[:,0],old[:,5:7],new,old[:,4]])
        assert np.isfinite(M).all()
        # Use the established Schur elimination, including all segment
        # nuisances, the common spline and robust fitting weights.
        with patch.object(ps,'directions',return_value=M):
            z,check=ps.profile_block(h,g,meta,y,compare=True,finer=(meta,y))
        np.testing.assert_allclose(z['response'],z['info'],rtol=1.e-6,atol=3.e-6)
        q=np.concatenate([np.arange(len(y['ix'])-1)+i*(len(y['ix'])-1) for i in [0,5,6]])
        z0=len(q)
        np.testing.assert_allclose(z['info'][:z0,:z0],refset['info'][np.ix_(q,q)],rtol=1.e-7,atol=5.e-6)
        np.testing.assert_allclose(z['rhs'][:z0],refset['rhs'][q],rtol=1.e-7,atol=5.e-6)
        z['common_directions']=names
        np.savez_compressed(OUT/f'{label}_{h:02d}.npz',**z)
        rec=dict(**check,method=label,temp=temp,rotation=rot,corr=corr,amp=amp,shift=shift)
        for k in range(3):
            f=M[:,k];a=M[:,3+k]
            rec['similar_'+names[k]]=((f*w)@a)/np.sqrt((w@f**2)*(w@a**2))
        rows.append(rec)
        print(h,label,round(corr,3),round(amp,3),round(shift,3),check['score_error'],flush=True)
    bg.save(OUT/f'block_{h:02d}.csv',rows)
def schur(J,b,n):
    if n==len(J):return J,b
    R=J[:n,n:]@inverse(J[n:,n:])
    return symmetric(J[:n,:n]-R@J[n:,:n]),b[:n]-R@b[n:]
def merged(key):
    data=[]
    for h in eligible():
        with np.load(OUT/f'{key}_{h:02d}.npz') as z:data.append((h,dict(z)))
    T,Q,P,b,R=combine_segments(data)
    u=len(Q)
    assert np.max(abs(P-R))<.0001
    with np.load(H/'fit_d50_s075.npz') as z:
        assert np.array_equal(T,z['T'])
        t=z['time'];ref=z['v'];refC=z['C']
    out=[];epochs=[]
    alt=dict(rigid=[0],ref=[0,1,2],odd=[0,2],theory=[0,4,5],asym=[0,5],
        second=[0,3],btWidth=[0,1,5],btOdd=[0,4,2],dual=[0,1,2,4,5],
        reverse=[0,4,5,1,2],plus=[0,1,2,3],triple=[0,1,2,3,4,5],
        static=[0,4,5,3],small=[0,1,2,6])
    # Marginal log density relative to a separate velocity on every date
    # with no variable line response, on one common pixel likelihood.
    for label,idx in alt.items():
        choose=np.r_[tuple(np.arange(u)+i*u for i in idx)]
        Z=P[np.ix_(choose,choose)];x=b[choose]
        S=Z.copy();S[u:,u:]+=np.eye(len(S)-u)/.75**2
        V=inverse(S);y=V@x
        logp=.5*(x@y-np.linalg.slogdet(S)[1])-(len(S)-u)*np.log(.75)
        if label=='rigid':zero=logp
        if label=='ref':
            np.testing.assert_allclose(V,refC,rtol=1.e-7,atol=1.e-7)
            np.testing.assert_allclose(y,ref,rtol=1.e-6,atol=1.e-7)
        a=dict(template=key,model=label,columns=' '.join(names[i] for i in idx),n=len(T),ln_extra=logp-zero)
        L=inverse(Z);free=L@x
        for i,k in enumerate(idx):
            z=slice(u*i,u*(i+1));name=names[k]
            h=free[z]@inverse(L[z,z])@free[z]
            a.update({name+'_rms':1000.*np.std(y[z]@Q),name+'_chi':h,name+'_p':chi2.sf(h,u)})
            if k in (2,5):
                a[name+'_corr']=np.corrcoef(free[z],ref[2*u:])[0,1]
                a[name+'_gain']=free[z]@ref[2*u:]/(ref[2*u:]@ref[2*u:])
            flux=y[z]@Q;sd=np.sqrt(np.diag(Q.T@V[z,z]@Q))
            for j,ii in enumerate(T):
                epochs.append(dict(template=key,model=label,term=name,ix=ii,shift=flux[j]*1000.,sd=sd[j]*1000.))
        out.append(a)
        if label in ['theory','dual','reverse','plus','triple','static','btOdd','btWidth']:
            name='cm'+key+label
            U,d=schur(S,x,3*u)
            np.testing.assert_allclose(inverse(U)@d,y[:3*u],atol=1.e-7)
            np.testing.assert_allclose(inverse(U),V[:3*u,:3*u],atol=1.e-7)
            np.savez_compressed(H/f'fit_{name}.npz',T=T,Q=Q,v=y[:3*u],C=V[:3*u,:3*u],time=t,
                vel=y[:u]@Q*1.e3,cov=(Q.T@V[:u,:u]@Q)*1.e6,cols=idx[1:3],M=U,b=d,sd=.75)
    d={a['model']:a['ln_extra'] for a in out}
    assert abs(d['dual']-d['reverse'])<1.e-5
    for r in out:r.update(vs_empirical=r['ln_extra']-d['ref'],vs_theory=r['ln_extra']-d['theory'])
    print(key,d,flush=True)
    return out,epochs
def combine():
    a=[];b=[];c=[]
    for key in plan:
        x,y=merged(key)
        a+=x;b+=y
    for k in eligible():c.extend(bg.read(OUT/f'block_{k:02d}.csv'))
    for name,v in [('summary',a),('epochs',b),('segments',c)]:
        p=list(dict.fromkeys(j for z in v for j in z))
        with (H/f'pixel_{name}.csv').open('w') as f:
            w=csv.DictWriter(f,p);w.writeheader();w.writerows(v)
if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    if sys.argv[1]=='merge':combine()
    else:one(eligible()[int(sys.argv[1])],list(plan))
