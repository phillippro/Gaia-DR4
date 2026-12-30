"""Out-of-sample support on B across omitted visits and time groups."""
from faint_scan import *
def logpred(X,y,s,keep):
    # Includes the predictive uncertainty of every linear coefficient.
    a=X[keep]/s[keep,None]
    q,r=np.linalg.qr(a)
    z=np.linalg.solve(r,q.T@(y[keep]/s[keep]))
    d=y[~keep]-X[~keep]@z
    W=np.linalg.solve(r.T,X[~keep].T).T
    M=np.diag(s[~keep]**2)+W@W.T
    v=-.5*(np.linalg.slogdet(M)[1]+d@np.linalg.solve(M,d)+len(d)*np.log(T))
    def direct(G):
        a=X[G]/s[G,None];b=y[G]/s[G]
        u,k=np.linalg.qr(a)
        x=b-u@(u.T@b)
        return -.5*(x@x+(len(b)-a.shape[1])*np.log(T))-np.log(abs(k.diagonal())).sum()-np.log(s[G]).sum()
    total=direct(np.ones(len(y),bool))
    assert abs((total-direct(keep))-v)<.0002
    return v
def cuts(t):
    allids=np.arange(len(t));night=groups(t,1.)
    for i in allids:yield 'visit',i,allids!=i
    for i in np.unique(night):yield 'night',int(i),night!=i
    seg=groups(t,7.)
    for i in np.unique(seg):yield 'arc',int(i),seg!=i
    for k in [2,4,6]:
        for i in range(k):
            L=int(max(night))+1
            yield 'interleaved'+str(k),i,(night%k)!=i
            yield 'block'+str(k),i,(night*k//L)!=i
def run(key,mode,harm,dest):
    d,drop=epochs(key,mode)
    t,u,v,y,s,J,z=readout(d,mode,harm)
    n=len(t)
    samples=[('all',0,np.ones(n,bool)),*cuts(t)]
    F=freqset();D=plane(F,t,u,v)
    ix=np.flatnonzero(F>=1./300.)
    A=systems[key];mb=float(A['fiducial_B_jupiter']);pi=float(A['plx_A'])
    row=[];responses=[]
    for tag,k,keep in samples:
        if sum(keep)<=J.shape[1]+6:continue
        work=[d[i]for i in np.flatnonzero(keep)]
        a,b,c,q,r,G,j,l,Z,X=geometry(work,mode,harm)
        assert np.array_equal(a,t[keep])
        # Fit the frequency only on the remaining observations.
        V,chi=trial(a,b,c,Z,q,F)
        z0,bins=optimize(a,b,c,Z,q,F,chi,10.,300.)
        if tag=='all':
            target=z0['period']
            A0=Z@plane(np.array([1./target]),t,u,v)[0]
            H=A0@np.linalg.pinv(A0)
            residual=Z@y
            dev=H@residual
            assert abs(np.linalg.norm(dev)**2-z0['peak'])<1.e-5
            model=X.T@dev
            res=X.T@residual
            for i,r in enumerate(d):
                responses.append(dict(key=key,mode=mode,harm=harm,i=i,transit=r['transit_id'],t=t[i],night=int(groups(t,1.)[i]),
                  ur=u[i],vr=v[i],n=r['n'],chi=r['chi'],sigma=s[i],total=np.hypot(s[i],j),residual=res[i],fitted=model[i],
                  excess=res[i]-model[i],contribution=2.*model[i]*res[i]-model[i]**2,angle=np.degrees(np.arctan2(u[i],v[i]))))
        pi_scale=amplitude(z0['period'],13.,mb,pi)
        def coeff(p):
            R=Z@plane(np.array([1./p]),a,b,c)[0];C=np.linalg.lstsq(R,Z@q,rcond=None)[0]
            return np.linalg.norm(R@C)**2,spectral(C)
        f0,amp=coeff(target)
        near=ix[abs(F[ix]-1./target)<1./np.ptp(t)]
        K=near[np.argmax(chi[near])]
        # No parameter is chosen using the held-out positions for the
        # blind prediction. The selected full-data clock is a sensitivity
        # experiment only, with an optimistic selection bias.
        base=dict(key=key,mode=mode,harm=harm,plan=tag,index=k,n=n,train=int(keep.sum()),held=int((~keep).sum()),
              first=min(t[~keep])if (~keep).any()else '',last=max(t[~keep])if (~keep).any()else '',
              jitter=j,target=target,period=z0['period'],peak=z0['peak'],axis=z0['axis'],fixedP=f0,fixed_amp=amp,
              hit=int(abs(1./z0['period']-1./target)*np.ptp(t)<1.),near_p=1./F[K],near_peak=chi[K],
              cap13=pi_scale,cap13_fixed=amplitude(target,13.,mb,pi))
        if not keep.all():
            probs={}
            s1=np.hypot(s,j)
            for name,p in [('null',0.),('blind',z0['period']),('fixed',target)]:
                X1=J if p==0. else np.c_[J,plane(np.array([1./p]),t,u,v)[0]]
                v1=logpred(X1,y,s1,keep)
                probs[name]=v1
            base.update(**probs,score=probs['blind']-probs['null'],selected=probs['fixed']-probs['null'])
        row.append(base)
    assert abs(sum(r['contribution']for r in responses)-row[0]['peak'])<1.e-5
    out=vf.OUT/dest;out.mkdir(exist_ok=True,parents=True)
    name=f'{key}_{mode}_{harm}.csv'
    vf.save(out/('cuts_'+name),row,list(dict.fromkeys(k for x in row for k in x)))
    vf.save(out/('data_'+name),responses)
    print(name,target,len(row),[(t,round(sum(r['score']for r in row if r['plan']==t),4))for t in ('visit','night','block4','interleaved4')],flush=True)
if __name__=='__main__':
    tab,keys,cases=sys.argv[1:4];k=keys.split(',');c=cases.split(',')
    i,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID','0')),len(c))
    mode,h=c[j].split('/')
    run(k[i],mode,int(h),tab)
