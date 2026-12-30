"""HD 4113. Permit a known 526-day Ab, a second planet on A, and a
satellite on C at once. Nested sampling is checked by both bridge paths."""
from check4113 import *
assert HOSTS[5]=='AAB'
def loadrun(m,j,rep):
    a=list(list_results(K,j,['both4113' if j==5 else 'planet4113']))
    fn,info=a[rep]
    with np.load(fn) as f:p={k:f[k] for k in ('u','x','lw','meta','chart')}
    target=Planet(m,HOSTS[j],info['scale'],chart=p['chart'])
    return target,p,info
def checkthree():
    rng=np.random.default_rng(50467)
    m=Model(K);L=[];w=m.nw
    assert w==9
    for r in range(3):
        old,d,info=loadrun(m,4,r)
        z=Planet(m,'AAB',info['scale'],chart=d['chart']);jac=z.verify(100)
        ix=resamp(probability(d['lw']),180,rng)
        before,X=old.batch(d['u'][ix],True)
        np.testing.assert_allclose(X,d['x'][ix],rtol=1.e-11,atol=1.e-7)
        raw=insert(d['u'][ix],rng.random((len(ix),7)),2,w)
        ln,F=z.batch(raw,True)
        assert np.isfinite(ln).all()
        score,M=m.batch(F,'AAB')
        mm=orbit_values(F,M,'AAB',w,2)
        checks=[];signals=[]
        for i,x in enumerate(F):
            v=x[:z.q];s=x[z.q:];v2=v[:w+14];vc=np.r_[v[:w],v[w+14:]]
            b,meta=m.score(v,'AAB',s)
            y=m.predict(v,'AAB')[0]
            y0=m.predict(v2,'AA')[0]
            C,comp,_=m.predict(vc,'B');track=C-m.predict(v[:w])[0]
            test=max(abs(y-y0-track));tol=max(abs(meta-M[i]))
            testmass=max(abs(np.array([mm['p'][i],mm['m'][i],mm['alpha'][i]/1000.])-comp[8:11]))
            checks.append(max(test,testmass,tol,abs(b-score[i]),abs(z(raw[i])-ln[i])))
            signals.append(max(abs(track[m.icol])))
            assert max(abs(track[~np.isin(np.arange(len(y)),np.arange(len(y))[m.icol])]))<1.e-9
        assert max(checks)<1.e-6 and max(signals)>1.e-4
        L.append(dict(rep=r,n=len(ix),error=max(checks),jac=jac,image_max=max(signals)))
    write('both4113_checks',L);print(L)
def fitboth(i):
    sample.Posterior=Planet
    sample.run(K,5,986300+i,[725,825,1125][i],['rwalk','rslice','rwalk'][i],[1.,.95,1.08][i],
               'base',None,'both4113',.055,99+6*i)
def bridges(rep,n=12288,reps=5):
    rng=np.random.default_rng(630199+rep)
    m=Model(K);larger,X,extra=loadrun(m,5,rep)
    Lout=[];w=m.nw
    W=probability(X['lw'])
    aa,ab,c=[orbit_values(X['x'],X['meta'],'AAB',w,j) for j in range(3)]
    # A crossing of radial ranges is a geometric warning, not a stability test.
    ok=(aa['apo']<ab['a']*(1.-ab['e']))|(ab['apo']<aa['a']*(1.-aa['e']))
    ii=resamp(W,n,rng)
    V=X['u'][ii];L,F=larger.batch(V,True)
    np.testing.assert_allclose(X['x'][ii],F,atol=1.e-7)
    for j,r in [(3,1),(4,2)]:
        smaller,p,info=loadrun(m,j,rep)
        assert larger.s==smaller.s
        np.testing.assert_allclose(X['chart'],p['chart'])
        ix=resamp(probability(p['lw']),n,rng)
        U=p['u'][ix];T,G=smaller.batch(U,True)
        np.testing.assert_allclose(p['x'][ix],G,atol=1.e-7)
        f=np.concatenate([larger.batch(insert(U,rng.random((n,7)),r,w))-T for _ in range(reps)])
        b=L-smaller.batch(drop(V,r,w))
        ans,overlap=ratio(f,b)
        split=[ratio(a,c0)[0] for a,c0 in zip(np.array_split(f,16),np.array_split(b,16))]
        entry=dict(rep=rep,j=j,n=n,reps=reps,ln=ans,ratio=np.exp(ans),overlap=overlap,
              independent=extra['logz']-info['logz'],err=np.std(split,ddof=1)/4.,
              forward=logsumexp(f)-np.log(len(f)),ess=1./(W@W),noncross=W@ok,
              hill=W@(c['apo']<c['limit']),logz=extra['logz'])
        for k,a in [('known',aa),('planet',ab),('C',c)]:
            for key in ('p','m','K','alpha'):
                for h,v in zip(['05','16','50','84','95'],quant(a[key],W,[.05,.16,.5,.84,.95])):
                    entry[k+'_'+key+h]=v
        Lout.append(entry);print(rep,j,ans,overlap,entry['err'])
    write('both4113_path%d'%rep,Lout)
if __name__=='__main__':
    {'check':lambda k:checkthree(),'fit':fitboth,'paths':bridges}[sys.argv[1]](int(sys.argv[2]))

