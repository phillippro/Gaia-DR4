"""Preselect visits using integration sets 0,1,2. Evaluate lost visits,
imperfect astrometric calibration and primary-velocity errors on sets 3,4.
All simulations share current observations. No data acquired or scheduled.
"""
from campaign import *
import os,itertools,functools
R=D/'profiles'/'risk'
def save(tag,rows):
    R.mkdir(exist_ok=True,parents=True)
    f=R/(tag+'.csv')
    with f.with_suffix('.tmp').open('w',newline='') as dest:
        w=csv.DictWriter(dest,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
    f.with_suffix('.tmp').replace(f)
def readrisk(tag):
    with (R/(tag+'.csv')).open() as f:return list(csv.DictReader(f))

def deletion(v,i):return tuple(j for j in v if i!=j)

def choices():
    # Deliberately avoid depending on immediate January access.
    # Preselection is entirely blind to the held-out predictive draws.
    m,h=train()
    E=instrument('100')
    @functools.lru_cache(None)
    def sep(v):
        H=contrasts(v,v,'offset','veo')
        g={k:measure(m[k],H,E) for k in ['target','steady','response']}
        a=distance(g['target'],g['response']);b=distance(g['target'],g['steady'])
        return min(a,b),a,b
    ranked=[];programs=[]
    def record(v):
        a,b,c=sep(v)
        l=[(sep(deletion(v,i))[0],i) for i in v]
        return dict(n=len(v),visits=pack(v),full=a,response=b,steady=c,
                    worst=min(l)[0],lost=min(l)[1],mean=np.mean([x[0] for x in l]))
    for n in (6,7):
        p=[record(v) for v in combinations(range(2,T),n)]
        assert len(p)==1716
        for key in ['full','worst']:
            other='worst' if key=='full' else 'full'
            for rank,r in enumerate(sorted(p,key=lambda z:(-z[key],-z[other],z['visits'])),1):
                r[key+'_rank']=rank
        ranked.extend(p)
        for k in (['worst','full'] if n==6 else ['worst']):
            x=next(r for r in p if r[k+'_rank']==1)
            programs.append(dict(program=k+str(n),**x))
        if n==6:
            programs.append(dict(program='balanced',**next(r for r in p if ids(r['visits'])==nights['balanced'])))
    # Keep only the moments needed to score. Add the per-orbit primary
    # jitter in a distinct sensitivity run, in m/s, after forming contrasts.
    joint={'pattern':h}
    for k in cases:
        s=np.concatenate([load(k,j)['star_jitter'] for j in range(3)])
        assert s.min()>=29.999 and s.max()<10001
        joint[k+'_mu'],joint[k+'_cov']=m[k]
        joint[k+'_varA']=np.mean(s**2)
    R.mkdir(exist_ok=True,parents=True)
    np.savez(R/'moments.npz',**joint)
    save('ranks',ranked);save('programs',programs)
    save('scatter',[dict(truth=k,rms=float(np.sqrt(joint[k+'_varA']))) for k in cases])
    for p in programs:print(p,flush=True)
    for k in cases:print(k,np.sqrt(joint[k+'_varA']),flush=True)
def designs():
    sets=[]
    for p in readrisk('programs'):
        name=p['program'];v=ids(p['visits'])
        for i in (-1,)+v:
            w=deletion(v,i)
            def add(model='100',data='veo',way='offset',star='off',images=None,err=50):
                sky=w if images is None else images
                rec=dict(program=name,lost=i,visits=pack(w),model=model if sky else 'none',
                         n=len(sky),data=data,fit=way,star=star,sigv=err,contam=int(bool(sky)))
                B=contrasts(w,sky,way,data)
                sets.append((dict(rec,dim=len(B)),B,instrument(model,err),sky))
            add()
            if name in ('worst6','worst7'):
                for model in ['30','late','excess','early','50','75','150','200']:add(model)
                add(data='all',star='ideal');add(data='all',star='scatter')
                add(data='sky');add(data='v')
                add(images=());add(data='v',images=())
                add(way='trend');add(way='season');add(way='both')
                for model in ('30','late'):
                    add(model,way='trend')
                    add(model,data='sky')
                    add(model,data='all',star='scatter')
                for err in (25,100):add(err=err)
    return sets

def trained():
    with np.load(R/'moments.npz',allow_pickle=False) as a:
        h=a['pattern'];m={k:(a[k+'_mu'],a[k+'_cov']) for k in cases}
        ext={k:(u,c+np.diag(np.r_[np.zeros(5*T),np.full(T,a[k+'_varA'])])) for k,(u,c) in m.items()}
    return m,ext,h
def sanity():
    m,ext,h=trained()
    sets=designs()
    val=[]
    for i,g in enumerate(sets):
        out=validate(ext if g[0]['star']=='scatter' else m,{i:g})
        for r in out:val.append(dict(index=i,**r))
    save('checks',val)
    print(len(sets),len(val),max(x['max_error'] for x in val),flush=True)
def assign(part,total):
    g=designs()
    return {i:z for i,z in enumerate(g) if i%total==part}
if __name__=='__main__' and sys.argv[1]=='choose':
    choices();sanity()

# Intermediate unflagged image errors need not behave like obvious failures.
# A negative code denotes an *additional* error on every date. This check
# falls outside both calibration laws, used to diagnose misspecification.
errors_one=(0,200,500,1000,2700)
extra_all=(-100,-400)
def modes(rec):
    return errors_one+extra_all if rec['contam'] else (0,)
def gen(m,ext,h,subset,rep):
    coeff={}
    for flg,state in [(False,m),(True,ext)]:
        base={i:u for i,u in subset.items() if (u[0]['star']=='scatter')==flg}
        coeff.update(train_scores(state,base))
    out={};truth_a={}
    prep={i:data_plan(*u) for i,u in subset.items()}
    for j,k in enumerate(cases):
        arr=load(k,rep);n=len(arr['model'])
        a=np.tile((arr['model'].astype(int)&1).astype(bool),2)
        truth_a[k]=a
        for g,w in enumerate(worlds):
            rng=np.random.default_rng(614220+rep*19549+317*g+2293*j)
            X,Z=draw(arr,w,h,rng,2)
            Z[:,:3*T]=(np.linalg.inv(np.linalg.cholesky(F))@Z[:,:3*T].reshape(len(X),3,T)).reshape(len(X),3*T)
            s=rng.normal(size=(len(X),T))*np.tile(arr['star_jitter'],2)[:,None]
            allerr=rng.normal(size=(len(X),2*T))
            choose=rng.uniform(size=(len(X),T))
            for i,(r,B,E,sky) in subset.items():
                M,W=prep[i]
                y=X@B.T+Z@M.T
                if r['star']=='scatter':y+=s@B[:,5*T:].T
                if r['contam']:
                    I=np.array(sky)
                    # Uniform random retained visit. Reusing priority and
                    # noise per date pairs the scheduling comparisons.
                    ix=choose[:,I].argmin(axis=1)
                    block=allerr[:,np.r_[I,I+T]]
                    one=(block*np.tile(np.eye(len(I))[ix],(1,2)))@W.T
                    many=block@W.T
                for error in modes(r):
                    z=y if error==0 else y+(one*error if error>0 else many*(-error))
                    l=[fast(z,coeff[i,t]) for t in ['response','steady','target']]
                    q=l[2]-np.logaddexp(l[0],l[1])+np.log(2.)
                    assert np.isfinite(q).all()
                    out[i,k,w,error]=q.astype('f4')
    return out,truth_a
def threshold(Q,A,i,rec):
    limits=[]
    for k in ('response','steady'):
        for w in worlds:
            for e in modes(rec):
                if e<0:continue
                for a in [0,1]:
                    v=Q[i,k,w,e][A[k]==a]
                    assert len(v)>3500
                    lim=float(np.quantile(v,.99,method='higher'))
                    limits.append((lim,k,w,e,a))
    return max(limits),max(x for x in limits if x[3] in (0,2700))
def evaluate_risk(subset,u,v,first,second):
    Q,A=u;W,Z=v
    output=[]
    for i,(r,_,_,_) in subset.items():
        lin,end=threshold(Q,A,i,r)
        assert lin[0]>=end[0]
        for k in cases:
            b=Z[k]
            assert len(b)==49152 and np.all(b[:24576]==b[24576:])
            for w in worlds:
                for e in modes(r):
                    L=W[i,k,w,e]
                    def stat(q):
                        # Keep the two noise draws of a state in one block.
                        p=q.reshape(2,-1).mean(0)
                        return q.sum(),q[b].sum(),p.std(ddof=1)/np.sqrt(len(p))
                    yes,ya,se=stat(L>lin[0]);yes0,ya0,_=stat(L>end[0])
                    assert yes0>=yes and ya0>=ya
                    output.append(dict(index=i,cal=first,test=second,threshold=lin[0],limit=lin[1],
                             shape=lin[2],bad=lin[3],astar=lin[4],endpoint=end[0],truth=k,world=w,err=e,
                             n=len(b),nA=b.sum(),passed=yes,A=ya,se=se,raw=yes0,rawA=ya0))
    return output
def run(part,total):
    subset=assign(part,total)
    m,ext,h=trained()
    assert 0<len(subset)<=10
    print('start',part,total,list(subset),flush=True)
    a,b=[gen(m,ext,h,subset,x) for x in (3,4)]
    d=evaluate_risk(subset,a,b,3,4)+evaluate_risk(subset,b,a,4,3)
    save('trials_%02d'%part,d)
    print(len(d),flush=True)
if __name__=='__main__' and sys.argv[1]=='run':
    run(int(os.environ['SLURM_ARRAY_TASK_ID']),int(sys.argv[2]))

