"""Period and phase controls on within-instrument optical diagnostics.

An exploratory spectrum is searched independently of Doppler data.
Variations in line widths and core-to-continuum ratios can invalidate
simple velocity interpretations. No tracer is used as a second RV datum.
"""
from clock14 import clocks
from rvscan import *
from scipy.stats import spearmanr
from types import SimpleNamespace
from scipy.linalg import svd
def data(field,mode):
    rows=[]
    m={r['src']:r for r in rd(P/'spectra14/indices.csv')}
    d=dataset('w14','check')
    for j,x in enumerate(d.rows):
        r=m.get(x['src'])
        if r is None:continue
        f=r['cfg']
        if ('onlyH'in mode and f=='ESP') or ('onlyE'in mode and f!='ESP'):continue
        if 'onlyOld'in mode and f not in ('H1','H2','H3'):continue
        if 'strong'in mode and float(r['snr'])<25.:continue
        if field in ['hk','h','k','hk2','blue','fix_hk'] and (float(r['ehk'])>=.04 or float(r['blue'])<=0.):continue
        y=float(r[field]);e=float(r.get('e'+field,'0'))
        if field=='fix_hk':e=float(r['fix_ehk'])
        assert np.isfinite(y+e)
        rows.append((j,x['bjd'],f,y,e,float(r['snr']),float(r['berv'])))
    a=sorted(set(x[2]for x in rows));S=np.array([a.index(x[2]) for x in rows])
    ix,t,_,y,e,n,b=[np.array(v)for v in zip(*rows)]
    g=SimpleNamespace(t=t,n=len(t),exposure=np.zeros(len(t)))
    # For a common amplitude fit, scale ratios to the within-site median.
    # Line shape diagnostics with signed or instrument-specific units
    # are put in robust dispersion units.
    err=np.zeros(len(y));cols=[]
    for k,f in enumerate(a):
        i=S==k;z=y[i];c=np.median(z)
        scatter=max(1.e-9,1.4826*np.median(abs(z-c)))
        sf=scatter if field in ['bis','fwhm','contrast','berv','snr'] or 'std'in mode else abs(c)
        y[i]=(z-c)/sf
        err[i]=np.hypot(e[i],max(scatter*.33,np.median(e[i])))/sf
        if 'unweight'in mode:err[i]=1.
        if 'level'in mode and f in ('H2','H3','H4'):continue
        cols.append((i if ('level'not in mode or f!='H1') else np.array([x[2]!='ESP'for x in rows])).astype(float))
    if 'shape'in mode:
        cols.extend([np.log(n/np.median(n)),b/30.,(b/30.)**2])
    return d,ix,g,S,y,err,np.column_stack(cols)
def proj(M,e):
    X=M/e[:,None]
    Q,v,_=svd(X,full_matrices=True)
    r=np.sum(v>1.e-9*v[0])
    return Q[:,r:].T/e
def standardized(y):return y*np.sqrt(len(y)/np.sum(y*y,axis=0))
def work(field,mode,nsim,seed):
    start=time.time()
    d,ix,g,S,y,err,M=data(field,mode)
    rg=np.random.default_rng(seed)
    # Permute standardized residuals within each instrument after
    # whitening and projection onto the current null model.
    kw=dict(field=field,mode=mode,n=g.n,t0=g.t.min(),t1=g.t.max(),sites=len(set(S)),seed=seed,N=nsim)
    out=[];curves=[]
    def model(range_name,lo,hi,extra,nstep):
        B=np.c_[M,extra]if extra is not None else M
        W=proj(B,err);obs=W@y;df=len(obs)
        z=standardized(obs)
        u=err*(W.T@obs)
        trial=np.empty((len(y),nsim))
        for j in set(S):
            take=S==j;Y=u[take];per=rg.random((sum(take),nsim)).argsort(axis=0)
            trial[take]=Y[per]
        Z=np.c_[z,standardized(W@(trial*err[:,None]))]
        freqs=bank(np.ptp(g.t),lo,hi,nstep)
        best=np.zeros(nsim+1);power=[]
        for j in chunks(freqs,512):
            A,B=score(g,W,z,freqs[j],True)
            raw=(A@Z)**2+(B@Z)**2
            best=np.maximum(best,np.max(raw,axis=0))
            power.extend(raw[:,0])
        i=int(np.argmax(power))
        P0=1./freqs[i];sa=best[0];tail=sum(best[1:]>=sa)
        base=dict(**kw,range=range_name,df=df,lo=lo,hi=hi,nf=len(freqs),period=P0,power=sa,q99=np.quantile(best[1:],.99),
                  tail=tail,permutation=(1.+tail)/(nsim+1.))
        if range_name=='long':
            for f,stat in zip(freqs,power):curves.append(dict(field=field,mode=mode,P=1./f,power=stat,fraction=stat/df))
        tc,pc=list(clocks())[0][1:];ex=T*(g.t-tc)/pc
        sig=W@(-np.sin(ex));a=sig@obs/(sig@sig)
        se=np.sqrt(np.sum((obs-a*sig)**2)/(df-1)/(sig@sig))
        base.update(phase_amp=a,phase_error=se,phase_t=a/se)
        for period in ([2756.,3217.,365.25]if range_name=='long'else [2.34771822,26.5,37.2,38.18,41.13,41.67,73.,76.5]):
            s=score(g,W,z,np.array([1./period]))[0][0]
            base['score_'+str(period)]=s
            base['fixed_'+str(period)]=(1.-s/df)**((df-2)/2.)
        out.append(base)
        return P0
    P0=model('long',500.,6500.,None,90)
    phase=T*(g.t-2458500.)/2756.
    if mode!='onlyE':model('rotation',10.,100.,np.c_[np.cos(phase),np.sin(phase)],6)
    # Measure correlations in the original within-instrument groups,
    # with both raw velocities and the larger Doppler orbit removed.
    with np.load(STORE/'orbit/w14_check_0.npz')as h:
        q=Orb(d).decode(h['z0'][None,:])
    z=d.v[ix];res=z-rv(d.t,q)[0,ix]
    for v in out:
        for name,X in [('raw',z),('resid',res)]:
            a=[];b=[]
            for s in set(S):
                take=S==s
                if sum(take)<4:continue
                def std(q):
                    p=q[take]
                    return (p-p.mean())/p.std()
                a.extend(std(y));b.extend(std(X))
                v[name+'_'+d.rows[ix[take][0]]['site']]=spearmanr(y[take],X[take]).statistic
            v[name+'_pooled']=np.corrcoef(a,b)[0,1]
        v['seconds']=time.time()-start
    return out,curves
if __name__=='__main__':
    tag=sys.argv[1];config=sys.argv[2].split(',');nsim=int(sys.argv[3])
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'));mode,field=config[i].split('/')
    result,curve=work(field,mode,nsim,nums('W14index_'+mode+field))
    root=OUT/tag;root.mkdir(parents=True,exist_ok=True)
    file=mode+'_'+field+'.csv'
    save(root/('p_'+file),result,list(dict.fromkeys(k for r in result for k in r)))
    if field in ('hk','ha','na','fwhm','bis'):save(root/('curve_'+file),curve)
    print([str([field,r['range'],round(r['period'],4),r['power'],r['permutation'],r['phase_t'],r['seconds']])for r in result])

