"""One velocity per night on CD−35 2722 B, including the two publication-only dates.

The two 2026 published points have a free *separate* zero point. Thus the
only new datum is the difference. Evaluate the 1-D likelihood conditional
on earlier data, integrating all marginalized GP/noise and orbit draws.
Also retain a sensitivity case in which the calibration resets at the change
of extraction and another allowing two additional independent 100 m/s errors.
"""
import sys
from prospective import *
from scipy.special import logsumexp,ndtr
from noise_post import F
def testdata(v):
    assert 'seg' in v
    te,be,y,C=field(v)
    t=T=te[:len(y)];b=be[:len(y)]
    assert len(y)==22
    a=read('cd_earth')
    pt,py,ps=np.loadtxt(D/'published.dat').T
    np.testing.assert_allclose(pt,column(a,'bjd_tdb'),rtol=0.,atol=1.e-7)
    same=abs(t[:,None]-pt)<.1
    assert same.sum()==21 and same.sum(0).max()==1 and same.sum(1).max()==1
    assert not np.any(same[:,-2:]) and np.all(pt[-2:]>max(t))
    assert all((k['public_overlap']=='True')==seen for k,seen in zip(a,same.any(0)))
    data=(np.r_[t,pt[-2:]],np.r_[b,column(a,'bary')[-2:]],y,C)
    return data,pt[-2:],py[-1]-py[-2],ps[-1]**2+ps[-2]**2
def summary(v,k,j,rep,w,ln,z,m,c,q,sig,check):
    logs=[];band=q['Pb']
    masks={'any':np.ones(len(w),bool)}
    if j>=2:
        masks.update(peak=(band>150.)&(band<200.),alias=(band>104.)&(band<123.),
                    adjacent=abs(band-171.11)<5.)
    for region,sel in masks.items():
        if w[sel].sum()<1.e-16:continue
        a=np.log(w[sel]);norm=logsumexp(a);p=np.exp(a-norm)
        u=m[sel];V=c[sel]
        assert np.min(V)>0
        point=-.5*(np.log(2*np.pi*V)+(z-u)**2/V)
        update=logsumexp(a+point)
        b=np.exp(a+point-update)
        before=p@u;after=b@u;res=p@(u*u+V)-before**2
        row=dict(data=v,law=k,model=j,rep=rep,case=check[0],region=region,ln_train=ln+norm,ln_final=ln+update,
            ln_cond=update-norm,observed=z,sigma=np.sqrt(sig),pred_mean=before,pred_var=res,mean_after=after,
            cdf=p@ndtr((z-u)/np.sqrt(V)),ess1=1./(b@b),wmax=b.max(),ess0=1./(p@p),prob=norm,
            gain_error=check[1],density_error=check[2])
        logs.append(row)
    return logs
def run(v,rep,smoke=False):
    data0,Tobs,datum,sig=testdata(v)
    out=[]
    for k in names:
        for j in range(4):
            tag='skyfit_%s_%s_grouped_%d_%d_0'%(v,k,j,rep)
            row,=read(tag)
            ln=float(row['logz'])
            with np.load(F/(tag+'.npz')) as f:
                w=f['w'];assert abs(w.sum()-1)<1.e-8 and abs(float(f['logz'])-ln)<1.e-7
                if smoke:
                    ii=np.argsort(-w)[:75]
                    w=w[ii];w/=w.sum();Y=f['y'][ii]
                else:Y=f['y']
                x=dict(zip(f['fields'],Y.T))
            values=[];gain=0.;error=0.
            for m in range(0,len(w),512):
                r={key:p[m:m+512] for key,p in x.items()}
                raw,a,d=compute(v,k,j>=2,data0,r,test=smoke,split=True)
                gain=max(gain,a);error=max(error,d)
                def var(what):
                    q=raw[what]
                    return q[:,0,0]+q[:,1,1]-2.*q[:,0,1]
                values.append(np.column_stack([raw['mean'][:,1],var('cov'),raw['orbit'][:,1],var('marginal')]))
            pred,V,orbit,P=np.vstack(values).T
            assert np.max(V-P)<1e-5
            for case,h,c in [('continue',pred,V),('reset',orbit,P),('loose',pred,V+2.*100.**2)]:
                out.extend(summary(v,k,j,rep,w,ln,datum,h,c+sig,x,sig,(case,gain,error)))
            print(v,k,j,rep,len(w),gain,error,flush=True)
    save(('unique_%s_%s_%d.csv'%('check' if smoke else 'votes',v,rep)),out)
if __name__=='__main__':
    v=sys.argv[1].split(',');idx=int(sys.argv[2]);run(v[idx%len(v)],idx//len(v),sys.argv[3]=='check')
