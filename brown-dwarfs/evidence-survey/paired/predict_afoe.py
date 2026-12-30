"""Score a withheld velocity series in HD 89744, including its drift.

Use one predictive density per same-night set, marginalizing the offset,
jitter and the stated AFOE-only slope. Compare forward importance estimates
to two-way bridge estimates if the refits with AFOE exist. The unknown
instrument zero point cancels from differences on the same held data.
"""
from drift import *
import check as orbit_ref
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp,expit
from scipy.optimize import brentq
SRC=P.parent/'outputs'/'proposals'
base='hd89744-ground-hip'
def curve(p,t,k):
    p0,e,t0,r,c,node,w=p[:,k:k+7].T
    m=T*((t/p0[:,None]+t0[:,None]+.5)%1.-.5)
    E=m.copy()
    for _ in range(12):E-=(E-e[:,None]*np.sin(E)-m)/(1.-e[:,None]*np.cos(E))
    D=(T/p0)[:,None]/(1.-e[:,None]*np.cos(E))
    x=-D*np.sin(E);y=D*np.cos(E)*np.sqrt(1.-e**2)[:,None]
    return (x*np.sin(w)[:,None]+y*np.cos(w)[:,None])*(KV*r*np.sqrt(1.-c*c))[:,None]
def controls(drop):
    a=Improved(base+'-afoe'+('-cut1' if drop else ''),3)
    assert a.src[-1]=='AFOE00'
    d=a.rv[a.rv[:,3]==len(a.src)-1]
    return d[:,:3].T
def densities(u,t,s,n,scales):
    # The log-uniform density in jitter has unit integral in this variable.
    a,b=leggauss(n)
    jitter=.0004*np.exp(.5*(a+1.)*np.log(1./.0004))
    V=s[:,None]**2+jitter**2
    W=1./V;G=W.sum(axis=0)
    X=t/Y
    X=X[:,None]-(X@W/G)
    H=(W*X*X).sum(axis=0)
    D=(u*u)@W-(u@W)**2/G
    g=u@(W*X)
    ll=-.5*((len(s)-1.)*np.log(T)+np.log(V).sum(axis=0)+np.log(G)+D)
    lnw=ll+np.log(.5*b)
    out=[]
    for sd in scales:
        q=(sd*.001)**2
        F=1.+q*H
        v=lnw+.5*(q*g*g/F-np.log(F))
        logp=logsumexp(v,axis=1)
        d=np.exp(v-logp[:,None])
        out.append(np.stack([logp,1000.*(d@jitter),1000.*np.sum(d*g/H,axis=1),
                     1000.*np.sum(d*q*g/F,axis=1)],axis=1))
    return np.stack(out)
def table(c,j,rep,drop,n=108,scales=(0.,15.,50.,150.)):
    t,y,s=controls(drop)
    with np.load(SRC/(search.stamp(c,j,rep)+'.npz')) as d:
        p,w=d['p'],d['w'];z=float(d['logz'])
    ix=w>1.e-20
    p,w=p[ix],w[ix];w/=w.sum()
    I=[];diag=[];eg=0.
    for first in range(0,len(w),2048):
        q=p[first:first+2048]
        b=curve(q,t,80);v=curve(q,t,14) if j&1 else b*0.
        u=y-b-v
        if first==0:
            for l,row in enumerate(q[:8]):
                a=row.copy()
                for pos,pred in [(80,b)]+([(14,v)] if j&1 else []):
                    a[14:21]=row[pos:pos+7]
                    np.testing.assert_allclose(pred[l],orbit_ref.displacement(t,a,1,0)[1][:,2]*KV,atol=1.e-10)
        d=densities(u,t,s,n,scales)
        if first==0:
            alt=densities(u,t,s,n*2,scales)
            eg=max(eg,float(np.max(abs(alt[:,:,0]-d[:,:,0]))))
            assert eg<.0001,eg
        I.append(d)
        # A simple weighted slope diagnostic uses a fixed 15 m/s extra
        # scatter. It stays out of the predictive density calculation.
        wp=1./(s**2+.015**2)
        dt=(t-np.average(t,weights=wp))/Y;h=wp@(dt**2)
        D=1000.*wp*dt/h
        diag.append(np.stack([(y-b)@D,v@D,u@D],axis=1))
    return w,z,np.concatenate(I,axis=1),np.vstack(diag),1000./np.sqrt(h),eg
def bar(l,w,k,v):
    fun=lambda z:w@expit(l-z)-v@expit(z-k)
    lo=min(l.min(),k.min())-10.;hi=max(l.max(),k.max())+10.
    z=brentq(fun,lo,hi)
    a=w*expit(l-z);b=v*expit(z-k)
    return z,2.*sum(a),a.sum()**2/(a@a),b.sum()**2/(b@b)
def act(rep,back=False):
    rows=[];labels=[]
    for j in range(4):
        for drop in (0,1):
            sigmas=[0.,15.,50.,150.]
            w,z,H,g,se,eg=table(base,j,rep,drop,108,sigmas)
            for si,sigma in enumerate(sigmas):
                L=H[si,:,0];lp=logsumexp(np.log(w)+L);W=np.exp(np.log(w)+L-lp)
                r=dict(j=j,rep=rep,omit=drop,slope=sigma,ln_pred=lp,ess=1./(W@W),maxw=max(W),check=eg,
                       prior_ess=1./(w@w),posterior_mean_jitter=W@H[si,:,1],post_mean_slope=W@H[si,:,3],
                       fixed_slope_se=se,ref_lnZ=z)
                for k,arr in enumerate(('required','predicted','unexplained')):
                    v=g[:,k]
                    for nm,val in zip(['05','16','50','84','95'],search.quantile(v,w)):r[arr+nm]=val
                r['two_tail']=w@(2.*norm.cdf(-abs(g[:,2])/se))
                variant=base+'-afoe'+('-cut1' if drop else '')+('-drift%d'%sigma if sigma else '')
                if back and (SRC/(search.stamp(variant,j,rep)+'.npz')).exists():
                    u,a,h,q,sd,err=table(variant,j,rep,drop,108,[sigma])
                    p=h[0,:,0]
                    lb,B,el,er=bar(L,w,p,u)
                    r.update(full_case=variant,full_lnZ=a,nested=a-z,bar=lb,overlap=B,left_ess=el,right_ess=er,delta=lb-lp,
                             full_check=err,mean_jitter=u@h[0,:,1],mean_slope=u@h[0,:,3])
                rows.append(r)
                print(j,rep,drop,int(sigma),round(lp,2),round(r['ess'],1),round(r.get('overlap',-1.),5),flush=True)
    write(P/('afoe_'+('both' if back else 'predict')+'_%d.csv'%rep),rows)
if __name__=='__main__':act(int(sys.argv[1]),sys.argv[2]=='both')
