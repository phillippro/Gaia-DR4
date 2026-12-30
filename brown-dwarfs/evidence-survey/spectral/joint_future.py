"""Independent posterior-predictive trials using one shared orbital draw per system.

Split four independent simulations across trials. Discard absolute zero
points. A velocity-only, a position-only and a joint trial see the same
simulated system and the same noise. Report the incremental score from
the position pair and the support of each predictive mixture.
"""
from score_joint import *
from scipy.special import expit
from scipy.stats import rankdata
scenarios=[('first2',[0,1],35.),('first5',[0,1,2,3,4],35.),('all6',list(range(6)),35.),('all100',list(range(6)),100.)]
scales=[.03,.10,.30,1.,3.]
def conditional(X,y,model):
    # Expand squared deviations only after centering the data.
    R,c,m=model
    if X is None:X=np.zeros((len(y),len(c)))
    for i in range(0,len(y),32):
        d=y[i:i+32,None,:]-m[None,:,:]
        X[i:i+32]=c-.5*np.einsum('ijk,jkl,ijl->ij',d,R,d,optimize=False)
    return X
def stats(L,Y,ess):
    n=len(L)//2;neg=L[:n];pos=L[n:]
    assert len(neg)==len(pos)
    z=rankdata(L)
    return dict(n=n,specificity=(neg<0).mean(),sensitivity=(pos>0).mean(),
        balanced=((L>0)==(Y>0)).mean(),
        AUC=(z[n:].sum()-n*(n+1.)/2.)/(n*n),
        true_strong=(pos>np.log(10.)).mean(),false_strong=(neg>np.log(10.)).mean(),
        log_gain=np.log(2.)-np.logaddexp(0.,-L*Y).mean(),brier=np.mean((expit(L)-(Y>0))**2),
        median0=np.median(neg),medianB=np.median(pos),lower_tail=np.quantile(L*Y,.01),
        min_ess50=np.median(ess),low50=(ess<50.).mean(),low10=(ess<10.).mean())
def run(v,index,n):
    j=index%4;rep=index//4;te=rep^1
    assert 0<=te<4
    label,idx,sig=scenarios[j]
    idx=np.array(idx)
    train=[paired(v,b,(rep,)) for b in (0,1)]
    test=[paired(v,b,(te,)) for b in (0,1)]
    assert all(np.ptp(x['lw'])<1.e-12 for x in train+test)
    rng=np.random.default_rng(94238+index*107+sum(map(ord,v)))
    H=contrasts(idx,np.ones(len(idx)));s=np.ones(6)*sig**2
    pos=[];vel=[];fits=[]
    for t,g in zip(test,train):
        m,S,_=observed(t,H,s)
        assert len(m)>=n
        a=rng.permutation(len(m))[:n]
        z=rng.normal(size=(n,len(H)))
        vel.append(m[a]+np.einsum('nij,nj->ni',np.linalg.cholesky(S[a]),z))
        pos.append(t['diff'][a])
        fits.append(form(observed(g,H,s)))
    Y=np.repeat([-1.,1.],n)
    noise=rng.normal(size=(2*n,2))*np.sqrt(2.)
    vel=np.vstack(vel);pos=np.vstack(pos)
    block=[conditional(None,vel,f) for f in fits]
    def compare(data):
        R=[];ess=[]
        for r in data:
            a=logsumexp(r,axis=1)
            R.append(a);ess.append(np.exp(2*a-logsumexp(2*r,axis=1)))
        return R[1]-R[0],np.minimum(*ess)
    L,E=compare(block)
    base=stats(L,Y,E)
    rows=[]
    for sd in scales:
        xy=pos+noise*sd
        # A common calibration vector cancels in the difference between visits.
        # Conditional on each trajectory, new imaging and RV errors are independent.
        S=[-.5*(((xy[:,0,None]-g['diff'][None,:,0])**2+(xy[:,1,None]-g['diff'][None,:,1])**2)/(2*sd*sd))
           for g in train]
        a,b=compare([g+h['lw'] for g,h in zip(S,train)])
        c,d=compare([g+h for g,h in zip(S,block)])
        # This identity checks determinant terms and shared-draw products
        # independently at several observations from each simulated class.
        diff=0.
        for i in [0,n]:
            check=[]
            for t in train:
                rows0=model_blocks(t,(vel[i],H,s),(xy[i],np.eye(2)*sd**2*2))
                check.append([score(*rows0[k])[0,0] for k in ('RV','sky','joint')])
            diff=max(diff,max(abs(np.subtract(*check[::-1])-np.array([L[i],a[i],c[i]]))))
        assert diff<2.e-7
        for key,m in [('RV',base),('sky',stats(a,Y,b)),('joint',stats(c,Y,d))]:
            rows.append(dict(data=v,split=rep,test=te,case=label,formal=sig,sd=sd,channel=key,check=diff,**m,
                           changed=np.mean(((c>0)!=(L>0))),delta_LL=np.mean(np.logaddexp(0.,-L*Y)-np.logaddexp(0.,-c*Y)),
                           dependence=np.median(abs(c-a-L)),depend95=np.quantile(abs(c-a-L),.95)))
    f=D/('joint_future_%s_%02d.csv'%(v,index))
    with f.open('w',newline='') as stream:
        w=csv.DictWriter(stream,list(rows[0]));w.writeheader();w.writerows(rows)
    print(v,index,n,max(r['check'] for r in rows),flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
