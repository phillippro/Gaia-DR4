"""Choose dates from previous seasons of posterior draws, score on a separate fit.
The hypothetical measurements have an arbitrary offset per channel. Only differences
between visits distinguish models. Dates do not guarantee telescope availability.
"""
from draws import *
from scipy.linalg import helmert
from scipy.stats import rankdata
import sys,time
def candidates(k):
    rows=[r for r in csv.DictReader(open(D/'inputs'/'pool.csv')) if r['hd']==k and int(r['season'])<=2]
    return rows[::3]
def draw(k,j,folders,n,rng,branch=''):
    X,M,w,*_=load(k,j,folders,minruns=len(folders))
    if branch=='peak':w*=((M[:,8]>=470.)&(M[:,8]<=540.))
    elif branch=='other':w*=((M[:,8]<470.)|(M[:,8]>540.))
    assert w.sum()>0.
    return X[resamp(w,n,rng)],ess(w)
def propagate(m,j,X,times):
    out=[]
    for lo in range(0,len(X),160):
        rel,A,B=predict(m,X[lo:lo+160],HOSTS[j],times)
        out.append(np.concatenate([rel[:,:,:2],B[:,:,2:],A[:,:,2:]],axis=2))
    return np.vstack(out)
def moments(p,noise):
    x=p.reshape(len(p),-1)
    return x.mean(0),np.cov(x.T)+np.diag(np.tile(noise**2,p.shape[1]))
def linear(mom,index,channels):
    ii=(np.array(index)[:,None]*4+channels).ravel()
    n=len(index);H=np.kron(helmert(n),np.eye(len(channels)))
    a,b=mom
    return H@a[ii],H@b[np.ix_(ii,ii)]@H.T
def distance(a,b):
    u,A=a;v,B=b
    V=(A+B)*.5
    ld=lambda X:np.linalg.slogdet(X)[1]
    s=(u-v)@np.linalg.solve(V,u-v)/8.+.5*ld(V)-.25*(ld(A)+ld(B))
    return np.clip(1.-np.exp(-s),0.,1.)
def select(mom,times,season,pairs,indices=None):
    # Start with one visit in each of two visibility windows, then add two per year.
    def fun(i):
        data={key:linear(mom[key],i,np.arange(3)) for key in set(sum(([u,v] for u,v in pairs),[]))}
        return np.mean([distance(data[u],data[v]) for u,v in pairs])
    if indices is None:
        a=np.where(season==1)[0];b=np.where(season==2)[0]
        val,c=max((fun([j,l]),(j,l)) for j in a for l in b)
        c=list(c);path=[val]
        for year in (1,2,1,2):
            use=(season==year)&(np.min(abs(times[:,None]-times[c]),axis=1)>=9.)
            val,i=max((fun(c+[j]),j) for j in np.flatnonzero(use))
            c+=[i];path+=[val]
    else:c=indices
    # Coordinate exchange retains a minimum intra-season separation.
    for q in range(6):
        change=0
        for j in range(len(c)):
            rest=np.delete(c,j)
            use=(season==season[c[j]])&(np.min(abs(times[:,None]-times[rest]),axis=1)>=9.)
            v,i=max((fun(list(rest)+[a]),a) for a in np.flatnonzero(use))
            if v>fun(c)+1.e-8:c[j]=i;change+=1
        if change==0:break
    return sorted(c),fun(c)
def logpred(y,stat):
    u,C=stat;L=np.linalg.cholesky(C)
    Z=np.linalg.solve(L,(y-u).T)
    return -.5*(Z*Z).sum(0)-np.log(np.diag(L)).sum()
def evaluate(pairs,model,validation,noise,epochs,rng):
    # Moment-matched classifier. Its decisions are tested against noisy, non-Gaussian
    # posterior predictions, never against simulations from the fitted Gaussian.
    out=[]
    draw={key:p[:,epochs]+rng.standard_normal((len(p),len(epochs),4))*noise for key,p in validation.items()}
    for name,chans in [('sky',[0,1]),('B_RV',[2]),('A_RV',[3]),('pair',[0,1,2]),('pair+A',[0,1,2,3])]:
        c=np.array(chans)
        stat={key:linear(v,epochs,c) for key,v in model.items()}
        g={k:(helmert(len(epochs))@p[:,:,c]).reshape(len(p),-1) for k,p in draw.items()}
        for u,v in pairs:
            def classify(P):
                return logpred(P,stat[v])-logpred(P,stat[u])
            x=classify(g[u]);y=classify(g[v]);n=len(x);m=len(y)
            acc=.5*((x<0).mean()+(y>0).mean())
            auc=(rankdata(np.r_[x,y])[n:].sum()-m*(m+1)/2.)/(n*m)
            out.append(dict(lo=u,hi=v,channels=name,distance=distance(stat[u],stat[v]),
                left_correct=np.mean(x<0),right_correct=np.mean(y>0),balanced=acc,auc=auc,n0=n,n1=m))
    return out
def summarize(k,tag,kind,rows,indices,values,quality):
    out=[]
    for j,i in enumerate(indices):
        for name,p in values.items():
            r=dict(hd=k,case=tag,validation=kind,epoch=j+1,date=rows[i]['calendar'],mjd=rows[i]['mjd'],
                   elong=rows[i]['elong_deg'],hypothesis=name,posterior_ess=quality[name])
            for key,z in [('east',p[:,i,0]),('north',p[:,i,1]),('B_velocity',p[:,i,2]),('A_velocity',p[:,i,3])]+[
                  ('delta_'+key,p[:,i,a]-p[:,indices[0],a]) for a,key in enumerate(['east','north','B','A'])]:
                for field,q in zip(['16','50','84'],np.quantile(z,[.16,.5,.84])):r[key+field]=q
            out.append(r)
    return out
def controlled(k,m,method,times,rng,n):
    v={};qual={}
    for j in [0,1,2]:
        pr=['main','slice'] if method=='selection' else ['third']
        x,e=draw(k,j,pr,n,rng);key=['M0','M1','M2'][j]
        v[key]=propagate(m,j,x,times);qual[key]=e
    if k=='206893':
        x,e=draw(k,2,pr,n,rng,'peak');v['P500']=propagate(m,2,x,times);qual['P500']=e
        X,M,w,z,*_=load(k,2,['fixed'],2)
        # Split by integration seed, avoiding any cross-use of the fixed-period draws.
        p=list(list_results(k,2,['fixed']))[int(method!='selection')][0]
        with np.load(p) as a:
            ww=probability(a['lw']);xx=a['x'][resamp(ww,n,rng)]
        v['P277']=propagate(m,2,xx,times);qual['P277']=ess(ww)
    return v,qual
def run(it,n=2048):
    st=time.time();k=IDS[it];m=Model(k);rows=candidates(k)
    rng=np.random.default_rng(73846+it)
    times=np.array([float(t['mjd']) for t in rows])
    season=np.array([int(r['season']) for r in rows])
    sigma=np.array([.10,.10,100.,[80.,5.,100.,4.,15.,5.][it]])
    select_data,trainQ=controlled(k,m,'selection',times,rng,n)
    validation,validQ=controlled(k,m,'validation',times,rng,n)
    moments0={a:moments(v,sigma) for a,v in select_data.items()}
    pairs=[('M0','M2'),('M1','M2'),('M0','M1')]
    focus=[('M0','P500'),('M0','P277'),('P277','P500')] if m.known else []
    scores=[];visits=[];predictions=[]
    for case,edges in [('general',pairs[:2])]+([('conditional',focus)] if m.known else []):
        ix,score=select(moments0,times,season,edges)
        for q,j in enumerate(ix):
            visits.append(dict(case=case,epoch=q+1,**rows[j],objective=score,sky=sigma[0],B_RV=sigma[2],A_RV=sigma[3]))
        for p,nm,ql in [(select_data,'selection',trainQ),(validation,'validation',validQ)]:
            predictions+=summarize(k,case,nm,rows,ix,p,ql)
        for v in [1.,3.]:
            err=sigma*np.array([v,v,v,1.])
            mom={a:moments(y,err) for a,y in select_data.items()}
            for how,inds in [('first_season',ix[:3]),('both',ix)]:
                for r in evaluate(pairs+focus,mom,validation,err,inds,rng):
                    scores.append(dict(hd=k,case=case,visits=how,noise_factor=v,**r))
        print(k,case,score,[rows[q]['calendar'] for q in ix],round(time.time()-st,2),flush=True)
    write('forecast_'+k,visits);write('forecast_scores_'+k,scores);write('ephemeris_'+k,predictions)
if __name__=='__main__':run(*[int(s) for s in sys.argv[1:]])

