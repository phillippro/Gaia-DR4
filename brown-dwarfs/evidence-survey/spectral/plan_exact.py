"""Full mixture likelihood for a fixed set of 2027 velocity and sky schedules.
Do not refit the schedules to the assessment draws. Use each 2027 posterior
particle and its own conditional noise covariance, with the same particle
for the velocities and sky predictions. The absolute intercept cancels.
"""
from plan_test import *
def bank(tag,h,large=False):
    means=[];K=[];logs=[]
    for r in TRAIN:
        with np.load(filename(tag,r,large)) as z:
            m,c=datum(z,h)
            means.append(m);K.append(c);logs.append(float(z['z_'+h]))
    count=32768 if large else 4096
    assert len(means[0])==len(means[1])==count
    return np.concatenate(means),np.concatenate(K),np.repeat(logs-logsumexp(logs)-np.log(count),count)
def mapped(b,H,use,s):
    M,C,L=b
    X=M[:,use]@H.T
    rv=use<N
    G=H[:,rv]
    if G.shape[1]:
        ix=use[rv]
        K=G@C[:,ix,:][:,:,ix]@G.T
    else:K=np.zeros((len(X),len(H),len(H)))
    K+=(H*(s*s))@H.T
    return X,K,L
def kernel(mu,K,logw):
    V=np.linalg.inv(K);sign,d=np.linalg.slogdet(K)
    assert np.all(sign>0.) and abs(logsumexp(logw))<1.e-8
    t=(V@mu[:,:,None])[:,:,0]
    i,j=np.tril_indices(mu.shape[1])
    W=np.column_stack([logw-.5*(d+(mu*t).sum(axis=1)),t,-V[:,i,j]*np.where(i==j,.5,1.)])
    return W
def density(Y,bank):
    mu,K,L=bank
    # Numerical centering without introducing a new intercept.
    a=mu.mean(axis=0);x=Y-a;mu=mu-a
    W=kernel(mu,K,L)
    i,j=np.tril_indices(x.shape[1])
    Z=np.column_stack([np.ones(len(x)),x,x[:,i]*x[:,j]])
    stop=min(256,4194304//len(mu))
    score=np.empty(len(x));eff=np.empty(len(x))
    # Each component is a Gaussian in the offset-free coordinates.
    for s in range(0,len(x),stop):
        d=Z[s:s+stop]@W.T
        M=d.max(axis=1)
        d-=M[:,None]
        np.exp(d,out=d)
        w=d.sum(axis=1)
        score[s:s+stop]=M+np.log(w)
        eff[s:s+stop]=w*w/np.einsum('ij,ij->i',d,d)
    error=0.
    for row in np.linspace(0,len(x)-1,8,dtype=int):
        g=x[row]-mu
        direct=logsumexp(L-.5*(np.sum(g*np.linalg.solve(K,g[:,:,None])[:,:,0],axis=1)+np.linalg.slogdet(K)[1]))
        error=max(error,abs(direct-score[row]))
    assert error<1.e-6
    return score,eff,error
def menu(sig):
    plans=read('design_selected_%d'%(sig+3))
    for u,r in enumerate(plans):
        a=int(r['n']);tag=r['plan'];s=float(r['sky'])
        if a==4 and tag=='tail_loss':yield u,r,False
        if a!=6:continue
        if tag in ('tail','tail_loss','moment_uniform'):yield u,r,False
        if tag=='tail_loss':yield u,r,True
        if (tag=='tail_loss_sky' and r['criterion']=='null') or (tag=='tail_loss_same' and s==.1):
            yield u,r,False
def test(k,n=8192,large=False):
    i,j=divmod(k,9);t,sig=divmod(j,3)
    tag=TAGS[t];h=PAIRS[i]
    rng=np.random.default_rng(117543+401*k)
    tr=[bank(tag,a,large) for a in h]
    sims=[]
    for rep in TEST:
        for a in h:
            x,lab=simulate(tag,[rep],a,rng,n)
            sims.append((x,rng.normal(size=x.shape),lab))
    rows=[];controls=[]
    for u,row,reset in menu(sig):
        if large and not (row['n']=='6' and not reset and (row['plan']=='tail_loss' or (row['plan']=='tail_loss_sky' and float(row['sky'])<.15))):continue
        R,I=[tuple(map(int,row[v].split())) for v in ('rv','images')]
        f,sd=float(row['sigma']),float(row['sky'])
        H,use,noise=projection(R,I,f,sd,reset)
        pieces=np.concatenate([(x[:,use]+noise*err[:,use])@H.T for x,err,lab in sims])
        pack=[mapped(b,H,use,noise) for b in tr]
        y0,y1=[density(pieces,q) for q in pack]
        ratio=(y1[0]-y0[0]).reshape(2,2,n)
        assert np.isfinite(ratio).all()
        ESS=np.stack([y0[1],y1[1]]).reshape(2,2,2,n)
        for l,rep in enumerate(TEST):
            a,b=ratio[l]
            cuts=[np.quantile(ratio[1-l,0],p) for p in (.99,.95)]
            auc=(rankdata(np.r_[a,b])[n:].mean()-(n+1)*.5)/n
            m=dict(tag=tag,comparison=h[1],split=rep,case=u,reset=int(reset),n=n,dates=row['dates'],images=row['image_dates'],
              plan=row['plan'],criterion=row['criterion'],nRV=len(R),nSky=len(I),formal=f,sd=sd,rank=len(H),
              AUC=auc,balanced=.5*((a<=0.).mean()+(b>0.).mean()),FP0=(a>0.).mean(),TP0=(b>0.).mean(),error=max(y0[2],y1[2]),
              ln_null=np.mean(a),ln_signal=np.mean(b),Pnull10=(a>np.log(10.)).mean(),Psignal10=(b>np.log(10.)).mean(),
              Pnull01=(a<-np.log(10.)).mean(),Psignal01=(b<-np.log(10.)).mean())
            for k1,cut in zip((1,5),cuts):
                m.update({'cut%d'%k1:cut,'FP%d'%k1:(a>cut).mean(),'TP%d'%k1:(b>cut).mean()})
            for lab in [0,1]:
                e=ESS[lab,l,lab]
                m['eff%d'%lab]=np.median(e)
                m['under50_%d'%lab]=(e<50.).mean()
                m['under10_%d'%lab]=(e<10.).mean()
                z=sims[2*l+lab][2]
                for donor in [0,1]:
                    mask=(z[:,0]%2==donor)
                    q=ratio[l,lab][mask]
                    name=('TP' if lab else 'FP')+'_host%d'%donor
                    m[name]=(q>cuts[0]).mean() if len(q)>200 else ''
            rows.append(m)
        print(k,u,len(H),round(np.median(y1[1]),2),round(auc,3),flush=True)
    assert len(rows)==(6 if large else 18)
    save(('design_repeat_' if large else 'design_density_')+'%02d.csv'%k,rows)
if __name__=='__main__':test(int(sys.argv[1]),large=len(sys.argv)>2)

