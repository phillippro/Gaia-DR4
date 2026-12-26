"""Predict omitted time groups with a training-only variance model and a shrinkage term."""
from study import *
def forecast(s,m,beta,X,rho,tau):
    # Unseen groups share the stellar residual constant, but no group effect.
    c=s.corr(beta)
    out=np.empty(s.st.n)
    shifted=np.empty(s.st.n)
    free=np.empty(s.st.n)
    scale=[]
    frac=[]
    for k,g in enumerate(np.unique(s.g)):
        inside=s.g!=g
        H=X[inside]
        z=s.fold[k,:,m]-c
        y=z[inside]
        group=np.eye(s.st.groups)[s.g[inside]-1]
        Z=np.c_[H,np.ones(len(y)),y]
        d=rho/(1.-rho+rho*group.sum(0))
        # Exact inverse of the block equicorrelation matrix.
        inv=(Z-group@(d[:,None]*(group.T@Z)))/(1.-rho)
        G=Z.T@inv
        B=np.linalg.solve(G[:-2,:-2],G[:-2,-2:])
        T=G[-2:,-2:]-G[-2:,:-2]@B
        assert T[0,0]>0 and T[1,1]>0
        off=T[0,1]/T[0,0]
        var=(T[1,1]-off*T[0,1])/(len(y)-H.shape[1]-1)
        weight=tau**2/(tau**2+var/T[0,0])
        j=~inside
        v=X[j]@B
        out[j]=z[j]-v[:,1]
        shifted[j]=out[j]-weight*off*(1.-v[:,0])
        free[j]=out[j]-off*(1.-v[:,0])
        scale.append(np.sqrt(var))
        frac.append(weight)
        if k==0:
            # Dense generalized least-squares prediction via covariance blocks.
            C=var*((1.-rho)*np.eye(len(y))+rho*(group@group.T))+tau**2
            W=np.linalg.solve(C,np.c_[H,y])
            a=np.linalg.solve(H.T@W[:,:-1],H.T@W[:,-1])
            u=tau**2*np.linalg.solve(C,y-H@a).sum()
            close(z[j]-X[j]@a-u,shifted[j],1.e-5)
    return rms(out),rms(shifted),rms(free),np.median(scale),np.median(frac)

def run():
    stars=cohort()+[tau_star()]
    var=table('variance')
    out=[]
    for m,method in enumerate(METHODS):
        t=var[(var.method==method)&(var.cohort=='all')].iloc[0]
        for s in stars:
            for freq in ([0.,385.2] if s.sid==TAU else [0.]):
                A=wave(s.a,freq)[0] if freq else None
                X=np.c_[s.X,A] if freq else s.X
                b=coefs(m,'visits')[0]
                base=rms(errors(s.held(A),s,b,m))
                fixed,partial,free,sc,wt=forecast(s,m,b,X,t.rho,t.tau)
                d=b.copy()
                d[:3]+=np.array([t.mean_adjustment,t.G_adjustment,t.color_adjustment])
                _,gls,_,_,_=forecast(s,m,d,X,t.rho,t.tau)
                if t.rho<1.e-9:close(fixed,base)
                out.append(dict(method=method,source_id=s.sid,side=s.st.split,days=freq,base=base,correlated=fixed,
                    partial=partial,free=free,gls=gls,visit_scale=sc,shrinkage_weight=wt))
    f=pd.DataFrame(out)
    store_table('noise_predictions',f)
    summary=[]
    for (m,d),a in f.groupby(['method','days']):
        for sample,mask in [('all',a.side!='target'),('red',a.side=='red'),('blue',a.side=='blue'),('target',a.side=='target')]:
            z=a[mask]
            if not len(z):continue
            for k in ['correlated','partial','free','gls']:
                gain=(z.base-z[k]).to_numpy()
                idx=np.random.default_rng(23122566).integers(len(z),size=(BOOT,len(z)))
                lo,hi=interval(np.median(gain[idx],axis=1)) if len(z)>1 else (np.nan,np.nan)
                summary.append(dict(method=m,sample=sample,days=d,model=k,n=len(z),baseline=np.median(z.base),
                      value=np.median(z[k]),median_gain=np.median(gain),lo=lo,hi=hi,better=(gain>1e-7).sum()))
    store_table('noise_scores',summary)
    print(pd.DataFrame(summary).query("method=='median' and sample in ['all','target']").round(3).to_string(index=False))

if __name__=='__main__':run()
