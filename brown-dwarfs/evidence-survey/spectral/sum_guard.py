"""New noise and posterior draws with respect to sum_dates.py training.
Protect the stellar-cancelling check by requiring every subset omitting
k dates to exceed the nominal threshold. Never select the largest signal.
"""
from sum_dates import *
def projectsets(v,k):
    m=len(v)-k
    mats=np.array([trans(s) for s in itertools.combinations(v,m)])
    return mats.reshape(-1,30),2*m-7
def minimum(Y,V,df):
    # Delay the max-p comparison until after projecting exactly the same
    # measured coordinates through every reduced nuisance design.
    a=np.empty(len(Y))
    assert df>0
    for j in range(0,len(Y),4096):
        z=Y[j:j+4096]@V.T
        u=z.reshape(len(z),-1,df)
        a[j:j+4096]=np.einsum('ijk,ijk->ij',u,u).min(1)
    return a
@functools.lru_cache(None)
def fpower(d):
    q=fisher.isf(.01,d,48)
    x=np.linspace(0.,20.,40001)
    y=ncf.sf(q,d,48,x*x)
    y[0]=fisher.sf(q,d,48)
    assert abs(y[0]-.01)<1.e-9 and np.isfinite(y).all() and y[-1]>.99999
    assert np.all(np.diff(y)>-1.e-10)
    return x,y
def evaluate_state(case,rep,small=False):
    (X,Z),A,mc=source(case,rep)
    records=[];trials=[]
    programs=table(K/'choice_fixed.csv')
    n=len(X)
    rng=np.random.default_rng(229121+1931*rep)
    N=2*n
    noise=rng.normal(size=(N,30));fault=rng.normal(size=(N,30))
    rank=rng.uniform(size=(N,15))
    scale=rng.chisquare(48,N)/48
    isA=np.tile(A,2)
    actual=[('drawn',X,np.ones(n,bool))]
    if case=='target':actual.append(('planet_copy',Z,(mc>0.)&(mc<=13.)))
    for program in programs:
        v=unpack(program['visits'])
        name=program['program']
        if name=='spectral7':
            assert next(t for t in programs if t['program']=='protected7')['visits']==program['visits']
            continue
        if small and name!='protected6':continue
        print(name,flush=True)
        for lost in (-1,)+v:
            w=omit(v,lost);g=trans(w)
            for truth,y,mask in actual:
                norm=rms(y@g.T)
                for s in ([30] if small else [15,20,25,30,35,40,50,75,100]):
                    q=norm/(np.sqrt(2)*s)
                    x,t,e=probabilities(len(g))
                    rate=np.interp(q,x,t)
                    cal=np.interp(q,*fpower(len(g)))
                    records.append(dict(program=name,v=pack(v),lost=lost,case=case,rep=rep,
                         truth=truth,degrees=len(g),error=s,n=int(mask.sum()),average=rate[mask].mean(),
                         A=rate[mask&A].mean(),noA=rate[mask&~A].mean(),calibrated=cal[mask].mean()))
        # Bad observations can be anywhere. Make the same draw for every
        # rule and visit count; choose distinct indices by iid priorities.
        ranks=rank[:,v].argsort(1)
        f1=np.zeros((N,15));f1[np.arange(N),np.array(v)[ranks[:,0]]]=1.
        f2=f1.copy();f2[np.arange(N),np.array(v)[ranks[:,1]]]=1.
        shocks=[np.zeros_like(noise)]+[fault*np.repeat(t,2,axis=1) for t in [f1,f2]]
        for k in (0,1,2):
            M,df=projectsets(v,k)
            cut=chi2.isf(.01,df)
            empirical=fisher.isf(.01,df,48)*df*scale
            for truth,y,mask in actual:
                y=np.tile(y,(2,1));included=np.tile(mask,2)
                for s in ([30] if small else [20,30,50,100]):
                    sigma=np.sqrt(2.)*s
                    for bad,amt in ([(0,0),(1,500),(2,500)] if s==30 else [(0,0)]):
                        data=y+noise*sigma+shocks[bad]*amt
                        a=minimum(data,M,df)/sigma**2
                        ok=a>cut;ac=a>empirical
                        trials.append(dict(program=name,v=pack(v),case=case,rep=rep,truth=truth,
                                k=k,subsets=len(M)//df,degrees=df,error=s,bad=bad,extra=amt,
                                n=int(included.sum()),p=ok[included].mean(),c=ac[included].mean(),
                                A=ok[isA&included].mean(),noA=ok[(~isA)&included].mean()))
    prefix=('verify' if small else 'guard')+'_'+case+'_'+str(rep)
    if not small:
        out(prefix+'_analytic',records);out(prefix+'_noise',trials)
    for r in trials:
        if int(r['k']) or int(r['bad']):continue
        q=next(g for g in records if g['program']==r['program'] and g['truth']==r['truth']
                            and g['error']==r['error'] and g['lost']==-1)
        assert max(abs(r['p']-q['average']),abs(r['c']-q['calibrated']))<.015,(r,q)
    print(prefix,len(records),len(trials),flush=True)
if __name__=='__main__':
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    if sys.argv[1]=='test':evaluate_state('target',3,True)
    else:
        assert sys.argv[1]=='run'
        evaluate_state(list(stages)[i%len(stages)],3+i//len(stages))
