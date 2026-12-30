"""Can repeat visits distinguish a satellite from spectral changes if one
night is poorly calibrated? Real error ellipses, offset/drift stress tests
and a second set of numerical integrations. No new observations.
"""
from joint_design import *
from scipy.linalg import null_space
from scipy.special import logsumexp

nights=dict(balanced=(3,4,9,10,12,14),spread=(0,3,6,7,10,14),
            focused=(0,3,6,7,10,13))
base=50.
def ellipse(row):
    e=float(row['eE'])*1.e3;n=float(row['eN'])*1.e3
    v=float(row['rho'])*e*n
    return np.array([[e*e,v],[v,n*n]])
x1,x2=[ellipse(r) for r in csv.DictReader(open(D/'visit_updates.csv')) if r['version']=='raw']
zeros=np.zeros((2,2))
# The comparison with a large floor is a sensitivity test. The old estimates
# of excess error are not measurements of the performance of any future run.
models={str(i):np.eye(2)*i*i for i in [30,50,75,100,150,200,250]}
models.update(early=x1,late=x2,excess=x2+np.eye(2)*400.**2,poor=x1+np.eye(2)*2700.**2)
def train():
    # All three pre-search fits. Each numerical integration has equal weight.
    # Use second moments of the full mixture, not the average covariance.
    x=[training(i) for i in range(3)]
    h=sum(k[0] for k in x)/3.
    m={}
    for lab in cases:
        mu,cov=zip(*(r[1][lab,'empirical'] for r in x))
        y=np.mean(mu,0)
        C=np.mean([g+np.outer(z-y,z-y) for z,g in zip(mu,cov)],0)
        m[lab]=(y,C)
    return m,h
def instrument(model,sigv=base):
    e=camera(sigv,1.,30.)
    e[3*T:5*T,3*T:5*T]=np.kron(models[model],np.eye(T))
    return e
def contrasts(v,sky,way,channel):
    v=tuple(v);sky=tuple(sky)
    H=select(v,sky,0 if channel=='sky' else (1 if channel=='v' else 3),channel=='all')
    if sky and way!='offset':
        t=np.array([float(dates[k]['bjd']) for k in sky])
        cov=[np.ones(len(t))]
        if way in ['trend','both']:cov.append((t-t.mean())/365.25)
        if way in ['season','both']:cov.append(np.array(sky)>=7)
        Z=np.array(cov)
        Q=null_space(Z).T
        assert len(Q)>0 and np.max(abs(Q@Z.T))<1.e-9
        R=Q@np.eye(T)[list(sky)]
        G=block_diag(np.zeros((0,3*T)),R,R,np.zeros((0,T)))
        H=np.vstack([H[(H[:,3*T:5*T]**2).sum(1)<.5],G])
    np.testing.assert_allclose(H@H.T,np.eye(len(H)),atol=1.e-9)
    assert np.max(abs(H@np.kron(np.eye(6),np.ones((T,1)))))<1.e-7
    return H
def evaluate(m,B,E):
    a,b,c=[measure(m[k],B,E) for k in ['response','target','shift']]
    return distance(a,b),distance(a,c)
def choose_dates(m):
    # Rank on free spectral slopes for both physical models. Candidate
    # six-night lists are known before calibration/validation runs 3 and 4.
    rows=[];e=instrument('100')
    for label,v in nights.items():
        for n in [2,3,4,5,6]:
            group=[]
            for sky in combinations(v,n):
                a,b=evaluate(m,contrasts(v,sky,'offset','veo'),e)
                c,d=evaluate(m,contrasts(v,sky,'trend','veo'),e) if n>2 else (0.,0.)
                f,g=evaluate(m,contrasts(v,sky,'offset','veo'),instrument('late'))
                group.append(dict(program=label,v=pack(v),sky=pack(sky),n=n,target=a,shift=b,
                                    drift=c,drift_shift=d,late=f,late_shift=g))
            for key in ['target','drift','late']:
                for j,r in enumerate(sorted(group,key=lambda x:-x[key])):r[key+'_rank']=j+1
            rows+=group
    return rows

def setups(rows):
    pairs={(r['program'],int(r['n'])):ids(r['sky']) for r in rows if int(r['target_rank'])==1}
    out=[]
    def add(label,channel,size,sky_model,way='offset',failure=False):
        v=nights[label];sky=() if not size else pairs[label,size]
        H=contrasts(v,sky,way,channel)
        E=instrument(sky_model)
        record=dict(program=label,data=channel,n=size,model=sky_model if size else 'none',
            fit=way,contam=int(failure),v=pack(v),sky=pack(sky),dim=len(H))
        out.append((record,H,E,sky))
    for label in nights:
        add(label,'veo',0,'100')
        add(label,'v',0,'100')
        for s in range(2,7):
            for model in ('30','100','late','early','excess'):
                add(label,'veo',s,model)
            if s in (2,4,6):
                for model in ('50','75','150','200','250'):
                    add(label,'veo',s,model)
                for model in ('30','100','late','excess'):
                    add(label,'sky',s,model)
                    add(label,'all',s,model)
                for model in ('late','100','excess'):
                    add(label,'veo',s,model,failure=True)
                if s>=4:
                    for model in ('30','100','late'):
                        for mode in ('trend','season','both'):
                            add(label,'veo',s,model,mode)
            if s in (3,5):
                add(label,'veo',s,'100','trend')
    return out
def train_scores(m,subset):
    # Score a mixture with no bad date (80%) or just one bad date (20%,
    # uniform over the observed dates). This mixture is NOT assumed in
    # validation. Test clean data and a bad date separately.
    scores={}
    for ik,(rec,H,E,sky) in subset.items():
        misc=[]
        if rec['contam']:
            for i in sky:
                G=np.column_stack([H[:,3*T+i],H[:,4*T+i]])*2700.
                misc.append(G)
        for k in cases:
            u,C=measure(m[k],H,E)
            L=np.linalg.cholesky(C);A=solve_triangular(L,np.eye(len(L)),lower=True)
            J=[]
            for G in misc:
                M=A@G
                Z=np.linalg.cholesky(np.eye(2)+M.T@M)
                J.append((M@np.linalg.inv(Z.T),np.log(np.diag(Z)).sum()))
            scores[ik,k]=u,A,-np.log(np.diag(L)).sum(),J
    return scores
def fast(x,coeff):
    u,A,c,J=coeff
    w=(x-u)@A.T
    val=c-.5*np.sum(w*w,1)
    if not J:return val
    gain=np.array([.5*np.sum((w@M)**2,1)-z for M,z in J])
    return val+np.logaddexp(np.log(.8),np.log(.2/len(J))+logsumexp(gain,axis=0))
def data_plan(rec,H,E,sky):
    # Project independent noise through the correct 2D Cholesky.
    M=np.linalg.cholesky(E)
    gain=H@M
    if not rec['contam']:return gain,None
    block=np.c_[H[:,np.array(sky)+3*T],H[:,np.array(sky)+4*T]]
    return gain,block
def evaluate_draws(m,h,subset,rep,rngbase,short=False):
    co=train_scores(m,subset);pred={};raw={}
    prep={i:data_plan(*u) for i,u in subset.items()}
    for j,k in enumerate(cases):
        arr=load(k,rep)
        for g,world in enumerate(worlds):
            rng=np.random.default_rng(rngbase+rep*19549+317*g+2293*j)
            X,Z=draw(arr,world,h,rng,1 if short else 2)
            # draw() has already correlated the V,E,O measurement errors.
            # Undo this so that the full covariance enters exactly once.
            Z[:,:3*T]=(np.linalg.inv(np.linalg.cholesky(F))@Z[:,:3*T].reshape(len(X),3,T)).reshape(len(X),3*T)
            true_a=np.tile((arr['model'].astype(int)&1).astype(bool),len(X)//len(arr['model']))
            raw[k,world]=true_a
            failures={}
            for size in [2,4,6]:
                index=rng.integers(size,size=len(X))
                err=rng.normal(size=(len(X),2))*2700.
                failures[size]=np.einsum('ij,ik->ijk',err,np.eye(size)[index]).reshape(len(X),-1)
            for i,(r,B,E,sky) in subset.items():
                M,W=prep[i]
                y=X@B.T+Z@M.T
                for contaminated in range(1+r['contam']):
                    d=y+(failures[r['n']]@W.T if contaminated else 0.)
                    l={t:fast(d,co[i,t]) for t in ['response','steady','target','shift']}
                    null=np.logaddexp(l['response'],l['steady'])-np.log(2.)
                    pred[i,k,world,contaminated,'large']=(l['target']-null).astype('f4')
                    pred[i,k,world,contaminated,'mixed']=(np.logaddexp(l['target'],l['shift'])-np.log(2.)-null).astype('f4')
    return pred,raw
def validate(m,subset):
    co=train_scores(m,subset)
    v=[]
    rng=np.random.default_rng(21688)
    for i,(r,B,E,sky) in subset.items():
        M,W=data_plan(r,B,E,sky)
        np.testing.assert_allclose(M@M.T,B@E@B.T,rtol=1.e-9,atol=1.e-7)
        for k in cases:
            u,C=measure(m[k],B,E)
            d=u+rng.normal(size=(12,len(u)))@np.linalg.cholesky(C).T
            v0=score(d,(u,C))
            if r['contam']:
                each=[v0+np.log(.8)]
                for l in range(r['n']):
                    H=W[:,[l,l+len(sky)]]*2700.
                    each.append(score(d,(u,C+H@H.T))+np.log(.2/r['n']))
                exact=logsumexp(each,axis=0)
            else:exact=v0
            approx=fast(d,co[i,k])
            err=np.max(abs(exact-approx))
            assert err<1.e-6,err
            v.append(dict(**r,case=k,max_error=err))
    return v
def report(subset,pred,raw,i0,i1):
    output=[]
    for i,(r,B,E,sky) in subset.items():
        for test in ['large','mixed']:
            for alpha in [.01,.05]:
                bounds=[]
                for k in ['response','steady']:
                    for g in worlds:
                        for corrupt in range(1+r['contam']):
                            x=pred[i0][i,k,g,corrupt,test];z=raw[i0][k,g]
                            for a in [0,1]:
                                d=x[z==a]
                                assert len(d)>3500
                                t=float(np.quantile(d,1.-alpha,method='higher'))
                                bounds.append((t,k,g,corrupt,a))
                bound,z0,w0,b0,a0=max(bounds)
                for k in cases:
                    for corrupt in range(1+r['contam']):
                        for g in worlds:
                            q=pred[i1][i,k,g,corrupt,test]
                            mask=raw[i1][k,g]
                            assert np.isfinite(q).all()
                            output.append(dict(r,truth=k,world=g,bad=corrupt,nominal=alpha,
                                    cal=i0,test=i1,score=test,threshold=bound,
                                    limiting=z0,scenario=w0,night=b0,ast=a0,ntrial=len(q),
                                    pass_rate=np.mean(q>bound),rate_noA=np.mean(q[~mask]>bound),
                                    rate_A=np.mean(q[mask]>bound),nA=int(np.sum(mask)),
                                    q10=float(np.quantile(q,.10)),median=float(np.median(q))))
    return output
def main(mode,part,step):
    m,h=train();d=choose_dates(m);sets=setups(d)
    if mode=='check':
        write('campaign_dates',d)
        v=validate(m,dict(enumerate(sets)))
        write('campaign_validate',v)
        print(len(sets),len(v),max(s['max_error'] for s in v),flush=True)
        reps=[1,2];subset={i:sets[i] for i in [0,5,21,next(i for i,u in enumerate(sets) if u[0]['contam'])]}
    else:
        assert mode=='run'
        reps=[3,4];subset={i:u for i,u in enumerate(sets) if i%step==part}
    assert len(subset)<=15
    print(len(subset),reps,part,step,flush=True)
    pred={};raw={};rows=[]
    for rep in reps:
        pred[rep],raw[rep]=evaluate_draws(m,h,subset,rep,328861,mode=='check')
    for i,j in (reps,reps[::-1]):rows+=report(subset,pred,raw,i,j)
    print(len(rows),flush=True)
    write('campaign_'+('test' if mode=='check' else 'data_'+str(part)),rows)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
