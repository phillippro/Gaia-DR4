"""Move real photospheric flux and recompute spectra, deformation and velocity.

Positive and negative injected RV curves test whether a true Doppler shift
can induce profile structure. A second experiment tests identifiability if
the NEW signal is in phase with the REAL measured asymmetry. Final set
removes coherent shape variations by random residual-block sign multipliers
and imposes the synthetic signal on that partially synthetic spectrum.
Use the frozen 15-segment selection in every experiment.
"""
from profile_merge import *
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.linalg import block_diag
from spline_fit import move
trial_spec=dict(real=(0.,169.4,0.),plus=(.195,169.4,0.),minus=(-.195,169.4,0.),
    quarter=(.195,169.4,.25),half=(.195,169.4,.5),off=(.195,59.7,.643),
    small=(.095,59.7,.643),fast=(.195,14.68,.31))
I=H/'injection'
def curves(tag):
    a,p,w=trial_spec.get(tag,trial_spec['plus'])
    data=bg.read(D/'epochs.csv')
    t=bg.col(data,'bjd')
    # e=0.35, omega=pi, periastron at BJD 2460281 less w cycles
    e=.35;M=2*np.pi*((t-2460281.)/p+w)
    U=M.copy()
    for _ in range(12):U-=(U-e*np.sin(U)-M)/(1.-e*np.cos(U))
    assert np.max(abs(U-e*np.sin(U)-M))<1.e-10
    return -a*((np.cos(U)-e)/(1.-e*np.cos(U))+e)
def compute(h,labels,seed=399440):
    I.mkdir(exist_ok=True);tic=time.time()
    g=pixels(h,.90)
    with np.load(H/f'block_{h:02d}.npz') as base:
        np.testing.assert_array_equal(base['ix'],g[0])
    orig=np.load(H/'fit_standard.npz')
    physical=np.zeros(23);physical[orig['T']]=orig['vel']/1000.
    alt=solve(g,1.45,.013,True,training='profiles')
    summary=[]
    for name in labels:
        v=curves(name)
        if name.startswith('wild'):
            # Preserve the fitted, non-Doppler calibration differences
            # between segments. Replace the common Doppler part. Keep
            # local covariance in consecutive blocks of ~12 good pixels.
            rng=np.random.default_rng(seed+100*h+int(name[4:]))
            q=move(g,alt[1],v-physical)
            r=alt[1]['flux_residual']
            j=alt[1]['idx'];u=np.arange(len(r))
            block=u//12+10000*j
            sign=rng.choice([-1.,1.],np.max(block)+1)[block]
            q[2][:,2]+=(sign-1.)*r
        else:
            assert name in trial_spec
            q=move(g,alt[1],v)
        z=solve(q,iterations=42,training='profiles')
        meta,y=z
        assert meta['max_dv']<.00015 and meta['max_sd']<2.3
        vals,row=profile_block(h,q,meta,y,False,finer=alt)
        row.update(name=name,max_dv=meta['max_dv'],max_sd=meta['max_sd'],seconds=time.time()-tic)
        np.savez_compressed(I/f'{name}_{h:02d}.npz',**vals)
        summary.append(row)
        print(name,h,meta['iterations'],round(row['max_rv_step'],5),round(row['seconds'],2),flush=True)
    bg.save(I/f'stats_{labels[0]}_{h:02d}.csv',summary)
def compress(tag):
    data=[]
    for h in eligible():
        with np.load(I/f'{tag}_{h:02d}.npz') as z:data.append((h,dict(z)))
    T,Q,P,b,R=combine_segments(data)
    base=np.load(H/'fit_d50_s075.npz')
    u=len(Q)
    assert np.array_equal(T,base['T']) and np.array_equal(Q,base['Q'])
    pick=np.r_[0:u,5*u:7*u]
    W=P[np.ix_(pick,pick)];c=b[pick];A=W.copy()
    A[u:,u:]+=np.eye(2*u)/.75**2
    V=inverse(A);v=V@c
    x0=np.linalg.solve(A[:u,:u],c[:u])
    raw=Q.T@x0*1000.
    yy=(v.reshape(3,-1)@Q)*1000.
    if tag=='real':
        for k,m in [('M',A),('C',V),('v',v),('b',c)]:
            np.testing.assert_allclose(m,base[k],atol=1.e-8,rtol=1.e-8)
    else:
        np.savez_compressed(H/f'fit_mock{tag}.npz',T=T,Q=Q,v=v,C=V,time=base['time'],b=c,M=A,
               vel=yy[0],sd=.75,cols=[5,6],real=P[pick],cov=Q.T@V[:u,:u]@Q*1.e6)
    compare=.5*(v@c-x0@c[:u]+np.linalg.slogdet(A[:u,:u])[1]-np.linalg.slogdet(A)[1])-2*u*np.log(.75)
    odd=yy[2];full=v.reshape(3,-1)*1000.
    ref=(base['v'].reshape(3,-1)@Q)*1000.
    known=curves(tag)[T]*1000.;known-=np.mean(known)
    rv0=np.load(H/'fit_standard.npz')['vel']
    syn=tag.startswith('wild')
    tr=trial_spec['plus' if syn else tag]
    row=dict(case=tag,wild=int(syn),n=len(T),K=tr[0]*1000.,P=tr[1],phase=tr[2],ln_shape=compare,
             rms_rigid=np.std(raw),rms_even=np.std(yy[1]),rms_odd=np.std(odd),rms_truth=np.std(known),
             raw_odd=np.corrcoef(raw,odd)[0,1],r_truth_shape=np.corrcoef(known,odd)[0,1] if any(known) else '')
    # Empirical transfer, first subtract the original measured series.
    # For wild multipliers the latent target is the injected orbit alone.
    d0=raw-(0. if syn else rv0);d=yy-(0. if syn else ref)
    for key,w in [('rigid',d0),('profile',d[0]),('odd',d[2]),('even',d[1]),('fixed_response',d[0]+.534*d[2]+.053*d[1])]:
        goal=0 if key in ('odd','even') else 1
        if known@known:row['gain_'+key]=(w@known)/(known@known)
        row['rms_error_'+key]=np.std(w-known*goal)
    return row,T,Q,full,V*1.e6,Q@known
def solve_linear(Y,C,s,true,refit,scale_prior=250.):
    # A fixed true template in the presence of an unknown even/odd slope.
    # Form a normalized likelihood. Integrate amplitude analytically under
    # N(0,250^2) m/s, integrate both slopes by importance sampling
    # with independent N(0,0.7^2) priors. Include modest extra white noise.
    n=Y.shape[1];J=np.eye(n)
    assert np.any(true) and s!=0.
    T=true/s
    def eval_one(x,extra=False):
        U=np.kron(np.r_[1.,-x],J)
        z=U@Y.ravel()
        G=U@C@U.T+J*25.**2
        a,b=np.linalg.solve(G,np.column_stack([z,T])).T
        h=T@b+1./scale_prior**2
        v=(T@a)/h
        l=-.5*(z@a+np.linalg.slogdet(G)[1]+x@x/.7**2)
        d=.5*(v*v*h-np.log(h*scale_prior**2))
        return (l,d,v,1./np.sqrt(h)) if extra else l+d
    if not refit:
        _,bf,m,err=eval_one(np.zeros(2),True)
        return dict(mean=m,sigma=err,lnB=bf,even=0.,odd=0.)
    # Optimize the two posterior modes separately, then use a deterministic
    # scrambled Sobol importance integral with a heavy-tailed proposal.
    from scipy.stats import qmc,t
    def integral(i):
        def fn(x):
            l,d,v,err=eval_one(x,True)
            return -(l+i*d)
        init=min((minimize(fn,x,method='BFGS',tol=1.e-7) for x in ([0.,-.5],[0.,0.])),key=lambda r:r.fun)
        x=init.x;S=np.eye(2)*.0002
        A=np.array([[(fn(x+u+v)-fn(x+u-v)-fn(x-u+v)+fn(x-u-v))/(4*.0002**2)
                    for u in S] for v in S])
        L=np.linalg.cholesky(np.linalg.inv(A))
        a=t.ppf(qmc.Sobol(2,scramble=True,seed=723411).random_base2(12),5)
        P=x+a@L.T
        l,d,m,e=np.array([eval_one(v,True) for v in P]).T
        z=l+i*d-t.logpdf(a,5).sum(axis=1)+np.log(np.linalg.det(L))
        w=np.exp(z-logsumexp(z))
        return dict(log=logsumexp(z)-np.log(len(z)),ess=1./(w@w),max_w=max(w),
                    avg=m@w,sd=np.sqrt(w@(e**2+(m-m@w)**2)),even=w@P[:,0],odd=w@P[:,1])
    a,b=integral(0),integral(1)
    return dict(mean=b['avg'],sigma=b['sd'],lnB=b['log']-a['log'],even=b['even'],odd=b['odd'],
                ess=min(b['ess'],a['ess']),max_w=max(b['max_w'],a['max_w']))
def combine(labels):
    rows=[];series=[];cal=[]
    for tag in labels:
        row,T,Q,Y,C,known=compress(tag)
        truth=curves(tag)[T]*1000.;truth-=np.mean(truth)
        rows.append(row)
        for j,k in enumerate(T):
            z=Y@Q[:,j]
            series.append(dict(case=tag,ix=k,injected=truth[j],velocity=z[0],even=z[1],odd=z[2]))
        if tag=='real':
            known=Q@curves('plus')[T]*1000.
        for joint in (False,True):
            r=solve_linear(Y,C,row['K'] or 195.,known,joint)
            cal.append(dict(case=tag,joint=int(joint),K_input=row['K'],**r))
        print(tag,row.get('gain_fixed_response'),cal[-1],flush=True)
    for key,z in [('results',rows),('series',series),('amplitudes',cal)]:
        bg.save(I/(key+'_'+labels[0]+'.csv'),z)
if __name__=='__main__':
    labels=sys.argv[2].split(',')
    if sys.argv[1]=='combine':combine(labels)
    else:compute(eligible()[int(sys.argv[1])],labels)
