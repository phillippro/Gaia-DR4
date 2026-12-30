"""Posterior-predict the GQ Lup GRAVITY visit after removing both coordinates.
Includes the shared camera registration conditional on the OTHER three dates.
Compare the published error ellipse, recalibrated dates and full interferometric
likelihoods as alternatives, without ever using two copies of the same exposure.
"""
from conditional import unpack,odds,Short,hosts,wquant,np,Path,sys,csv,D,write,logsumexp
sys.path.append(str(D.parent/'gravity'))
import held_c as hc
from scipy.linalg import cho_solve
from scipy.ndimage import maximum_filter
from scipy.special import log_ndtr
DATA=D.parent/'gravity'
HD='gqlup';MJD='59805';OMITTED=9;RUN=D.parent/'outputs'/'gqhold'
def weighted(L,i,logz=0.):
    t=logsumexp(L);w=np.exp(L-t);agg=np.bincount(i,weights=w)
    return dict(ln_relative_uniform=t-np.log(len(L))+logz,unique_ess=1./(agg@agg),max_weight=agg.max(),split=0.,outside=0.,nodes=1,n=len(i))
def maps(ind):
    # Preserve the two sides of the bracketed observation. The first
    # pointing uses four raw integrations and all five possible calibrators.
    v,ds,refine=[(0,.15,4),(0,.108,4),(1,.15,4),(11,.15,4),(5,.15,4),(6,.15,4),(4,.15,4)][ind]
    return v,ds,refine
def field(tag,idx,science):
    var,step,refine=maps(idx)
    assert set(science).issubset({1,3,5,7}) and len(set(science))==len(science)
    lab,s=hc.model(HD,MJD,var,subset=[0,2,4,6,8]+science)
    mjd=float(np.mean([np.mean(hc.archive(HD,j)['MJD']) for j in science]))
    assert 59805.<mjd<59806.
    axis,w=s.grid(.35,{'all':None});z=w['all']
    near=s.origin+axis[np.array(np.unravel_index(np.argmax(z),z.shape))[::-1]]
    # Refine the profiled flux gain independently of the orbital prediction.
    from scipy.optimize import minimize
    res=minimize(lambda p:-s.get(p),near,method='Nelder-Mead',options=dict(xatol=1.e-6,fatol=1.e-7))
    gain=-res.fun
    err=abs(gain-s.exact(res.x))
    assert err<max(.01,gain*2.e-4)
    df=2*sum(t.n-t.Q.shape[1]//2 for t in s.r)-len(s.labels)-2
    multiplier=max(1.,(s.total-gain)/df)
    choices=[u for u in hc.spec(HD,multiplier) if u[0] in ('main','hot')]
    grids,h=hc.build(s,step,choices);out=[];pred=[]
    data=[(c,j,post(j,c,mjd)) for c in range(2) for j in range(4)]
    for (opt,amp,scale),rect in zip(choices,grids):
        ld=hc.resample(hc.smooth(rect),refine)
        dy=h/refine
        ln=logsumexp(ld);ld-=ln;np.exp(ld,out=ld)
        center=s.origin;n=len(ld);area=(2*s.radius)**2
        peak=center+dy*(np.array(np.unravel_index(ld.argmax(),ld.shape))[::-1]-.5*n+.5)
        ix=int(np.ceil(1./dy));edge=1.-ld[ix:-ix,ix:-ix].sum()
        nearpub=np.array([-699.876,112.491])
        row=dict(tag=tag,task=idx,fit=lab,mjd=mjd,science=' '.join(map(str,science)),rows=len(s.r),dof=df,
                 east=peak[0],north=peak[1],noise=opt,multiplier=scale,amp=amp,step=dy,edge=edge,profile=gain,
                 profile_error=err,reference_distance=np.linalg.norm(peak-nearpub),relative=ln-2.*np.log(n))
        out.append(row);print(row,flush=True)
        for sd in [.20,.50,1.,2.]:
            tile,pitch=hc.density(ld/dy**2,dy,sd)
            for rep,j,d in data:
                r=hc.integrated(d['mu'],d['L'],d['idx'],tile,pitch,center,area,
                   np.random.default_rng(29610+rep*4+j),nodes=32 if idx==0 else 16)
                # The same detector failure component for every hypothesis.
                u=dict(row,rep=rep,model=j,sd=sd,**r)
                u['safe']=np.logaddexp(np.log(.10),np.log(.90)+r['ln_relative_uniform'])
                pred.append(u)
    write('gq_field_'+tag+'_'+str(idx),out);write('gq_pred_'+tag+'_'+str(idx),pred)
def post(j,rep,t,valid=False,n=12288):
    # A fixed time affects only the predicted date, not any training term.
    from nested import cuts
    p,g=unpack(cuts().index('skipim9'),j,rep)
    rng=np.random.default_rng(886128+j*10+rep)
    ix=np.searchsorted(np.cumsum(g['w']/g['w'].sum()),(np.arange(n)+rng.random(n))/n)
    rng.shuffle(ix)
    x=g['x'][ix];a=g['a'][ix]
    m=Short(HD,'base');a0=np.array([18,19]);other=np.arange(len(m.image))
    ids=m.jB[~np.isin(m.jB,a0)]
    assert np.array_equal(ids,[16,17,20,21,22,23])
    m.packed[5+6*a0]=t
    y=m.evaluate(x,hosts[j])[0]
    # Gaussian posterior for the common camera offset conditional on the
    # retained GRAVITY visits. Per-visit jitter remains independent.
    assert np.max(abs(m.C[np.ix_(a0,ids)]))<1e-12
    B=m.C[np.ix_(ids,ids)]
    H=np.tile(np.eye(2),(3,1))
    q=a[:,0]**2
    prec=np.linalg.inv(B[None]+np.eye(6)[None]*q[:,None,None])
    V=np.linalg.inv(np.eye(2)/.020**2+H.T@prec@H)
    e=m.y[ids]-y[:,ids]
    shift=(V@H.T@prec@e[:,:,None])[:,:,0]
    mu=y[:,a0]+shift
    cov=V+q[:,None,None]*np.eye(2)
    meas=m.C[np.ix_(a0,a0)]
    if valid:
        t1=p.m.evaluate(x[:16],hosts[j])[0]
        np.testing.assert_allclose(y[:16,p.m.take],t1,rtol=1.e-9,atol=1.e-8)
        for k in range(16):
            C=m.covariance(a[k]);use=np.flatnonzero(p.m.take)
            assert np.all(m.H[a0]==0)
            L=C[np.ix_(a0,use)]@np.linalg.inv(C[np.ix_(use,use)])
            np.testing.assert_allclose(mu[k],y[k,a0]+L@(m.y[use]-y[k,use]),rtol=1.e-10,atol=1.e-8)
            np.testing.assert_allclose(cov[k]+meas,C[np.ix_(a0,a0)]-L@C[np.ix_(use,a0)],rtol=1.e-10,atol=1.e-10)
    return dict(mu=mu,cov=cov,L=np.linalg.cholesky(cov),idx=ix,C=meas,y=m.y[a0],logz=float(g['logz']))
def check():
    trials=[];edge=[];pred=[]
    from nested import cuts
    for rep in range(2):
        for j in range(4):
            d=post(j,rep,59805.051,True)
            q=dict(rep=rep,model=j,ncheck=16,logz=d['logz'])
            for k,c in enumerate(('east','north')):
                for s,v in zip(('05','16','50','84','95'),np.quantile(d['mu'][:,k],[.05,.16,.5,.84,.95])):q[c+s]=v
            pred.append(q)
            for delta,case in [(np.zeros(2),'published'),(np.array([-.2082771193,.330013032]),'file_center')]:
                for s in ([0.,.1,.2,.5,1.,2.] if case=='published' else [.2,.5,1.,2.]):
                    B=d['cov']+np.eye(2)*s*s+(d['C'] if case=='published' else 0.)
                    r=d['y']+delta-d['mu']
                    u=-.5*np.einsum('ni,nij,nj->n',r,np.linalg.inv(B),r)-np.log(2.*np.pi)-.5*np.linalg.slogdet(B)[1]
                    t=weighted(u,d['idx'],np.log(70.**2))
                    trials.append(dict(rep=rep,model=j,version=case,sd=s,**t))
        for j in [0,1]:edge+=odds(cuts().index('skipim9'),rep,j,14)[:1]
    write('gq_forecast',pred);write('gq_repeat_edges',edge);write('gq_ellipse',trials)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:field(sys.argv[1],int(sys.argv[2]),list(map(int,sys.argv[3].split(','))))
