"""Conditional line morphology at the published CD-35 B waveform.

The observable for each line response is its projection on one
zero-mean waveform. Marginalize arbitrary nightly changes in the
orthogonal subspace before comparing a displacement and a brightness
asymmetry. Signal templates are fixed from earlier work on the SAME
exposures. Conditional amplitudes and profile losses are diagnostics,
never independent period evidence.
"""
from strip_map import KEYS,OUT,bg,D,lc,np,H,allowed,sys,RUNS
from profile_merge import combine_segments,inverse,symmetric
from types import SimpleNamespace
from scipy.linalg import solve_triangular
from scipy.stats import chi2
import clock_fit as cl
from functools import lru_cache
from itertools import product
CANDIDATE=cl.amps[0]/1.e3
@lru_cache(1)
def cached(label):
    saved=[]
    for h in allowed(label):
        with np.load(OUT/label/f'block_{h:02d}.npz')as f:
            saved.append((h,dict(f)))
    return saved
def star(label,omit=(),scale=.55):
    d=[(h,q)for h,q in cached(label)if h not in omit]
    T,Q,P,b,R=combine_segments(d,cal=scale,keys=KEYS)
    u=len(Q);k=len(KEYS)
    cov=inverse(P);val=cov@b
    nights=bg.col([bg.read(D/'epochs.csv')[i]for i in T],'bjd')
    rigid=inverse(P[:u,:u])@b[:u]
    if label!='tight'and not omit and scale==.55:
        with np.load(H/'fit_standard.npz')as z:
            assert np.array_equal(T,z['T'])
            assert np.max(abs(rigid-z['v']))<1.e-6
    m=np.max(abs(P@cov-np.eye(k*u)))
    assert m<1.e-4,(label,m)
    checks=[bg.read(OUT/label/f'check_{h:02d}.csv')[0]for h,q in d]
    moments=np.array([float(checks[0]['mom'+str(j)])for j in range(4)])
    lab=dict(label=label,cal=scale,mask=' '.join(map(str,omit)),segments=len(d),
        identity=m,pixels=sum(int(v['pixels'])for v in checks),vsini=checks[0]['vsini'],
        reg=checks[0]['reg'],limb=checks[0]['limb'],moment=sum(moments),contrast=np.mean(bg.col(checks,'contrast')))
    return dict(t=nights,Q=Q,P=P,b=b,R=R,cov=cov,y=val,rigid=rigid,moments=moments,lab=lab)
def extract(x,selection,clock='one'):
    t=x['t'];u=len(t)-1;k=len(KEYS)
    low=np.min(abs(t[:,None]-cl.Y[[1,2,11,12],0]),axis=1)<.1
    seasons=1+(t>2460500.).astype(int)+(t>2460900.).astype(int)
    if selection.startswith('drop'):good=(np.arange(len(t))!=int(selection[4:]))
    else:good=dict(full=t>0,no_low=~low,overlap=np.min(abs(t[:,None]-cl.Y[:,0]),axis=1)<.1,
            no1=seasons!=1,no2=seasons!=2,no3=seasons!=3)[selection]
    raw=cl.template(t)
    f=raw[:,0]if clock=='one'else raw[:,2]
    h=good*(f-np.mean(f[good]));a=x['Q']@(h/(h@h))
    L=np.kron(np.eye(k),a)
    C=symmetric(L@x['cov']@L.T)
    y=L@x['y']
    # Full response to another input spectrum learned at a finer
    # resolution. Include the time mean only for the complete waveform.
    J=np.kron(np.eye(k),(x['Q']@f)[:,None])
    response=L@x['cov']@x['R']@J
    schur_err=abs(L@J-np.eye(k)).max()
    assert schur_err<1.e-7
    basevar=inverse(x['P'][:u,:u]);rigid=a@x['rigid'];rigid_sd=np.sqrt(a@basevar@a)
    # In the projected diagnostic the component orthogonal in time is
    # unconstrained. Reconstruct constrained normal equations to check.
    d=x['P'].shape[0]
    z=x['y']-x['cov']@L.T@np.linalg.solve(C,y)
    check=max(abs(L@z))
    loss=(z-x['y'])@x['P']@(z-x['y'])
    check=max(check,abs(loss-y@np.linalg.solve(C,y))/(1.+abs(loss)))
    assert check<1.e-5,(x['lab'],check)
    lab=dict(**x['lab'],selection=selection,nights=int(good.sum()),clock=clock,power=h@h,check=check,loss0=loss,
        raw=rigid*1.e3,raw_sd=rigid_sd*1.e3,transfer=response[0,0])
    return y,C,lab,response
def maps():
    # One hemispheric contrast, a linear ramp approximated by strips,
    # the outer strip only, or independent widths. Pure thermal uses
    # the same strip basis, exchanging warm and cool covering fractions.
    yield 'none','none',np.zeros((len(KEYS),0))
    for k,start in [('gray',3),('thermal',7)]:
        A=np.eye(len(KEYS))[:,start:start+4]
        for kind,x in [('step',np.ones(4)),('tilt',np.array([.15,.44,.69,.90])),('edge',np.eye(4)[-1]),('bands',np.eye(4))]:
            yield k,kind,(A@x).reshape(len(KEYS),-1)
    yield 'mix','bands',np.eye(len(KEYS))[:,3:]
def shape_matrix(C,shape,jitter,power):
    V=C.copy();V[0,0]+=jitter*jitter/power
    # An independent unconstrained nuisance is exactly removed by
    # subsetting the measured covariance. Keep all other coefficients.
    select=np.arange(len(C))
    if shape=='width':select=np.delete(select,1)
    elif shape=='both':select=np.delete(select,[1,2])
    elif shape=='moderate':
        V[1,1]+=.25**2;V[2,2]+=.25**2
    else:assert shape=='fixed'
    W=solve_triangular(np.linalg.cholesky(V[np.ix_(select,select)]),np.eye(len(C))[select],lower=True)
    return W
def finite_box(M,z,bound,q=None):
    # Exhaust the at most 3^4 faces. Profile the unconstrained
    # translation analytically. Verify global optimality by the KKT
    # signs and check that the parent model is always feasible.
    if q is None:A,b=M,z
    else:
        P=np.eye(len(q))-np.outer(q,q)/(q@q);A,b=P@M,P@z
    best=np.inf
    for tag in product([0.,-1.,1.],repeat=A.shape[1]):
        x=np.array(tag)*bound;free=(x==0.)
        if free.any():
            x[free]=np.linalg.lstsq(A[:,free],b-A@x,rcond=None)[0]
            if max(abs(x))>bound+1.e-9:continue
        v=A@x-b;loss=v@v
        if loss<best:
            best=loss;fit=x
            if free.all():break
    r=A@fit-b;grad=A.T@r
    stationary=np.max(abs(fit-np.clip(fit-grad,-bound,bound)))
    assert stationary<1.e-5 and np.isfinite(best),(stationary,bound)
    if q is not None:fit=np.r_[q@(z-M@fit)/(q@q),fit]
    return SimpleNamespace(x=fit,cost=best*.5)
def fits(y,C,lab,R,moment,shape='width',jitter=0.,bounds=True):
    W=shape_matrix(C,shape,jitter,lab['power'])
    z=W@y;q=W[:,0]
    ref=q@z/(q@q);ref_sd=(q@q)**-.5
    r=z-q*ref;base=r@r
    out=[];limits=[];prior=[];inject=[]
    T=lab['contrast']
    for group,kind,A in maps():
        e=A.shape[1];m=W@A
        X=np.c_[q,m]
        # Fit the shift and the surface profiles jointly. Compare
        # the map by itself on precisely the same modes and scales.
        U=inverse(X.T@X);k=U@X.T@z;s=np.sqrt(U[0,0])
        rr=z-X@k;rss=rr@rr
        if e:
            a=np.linalg.lstsq(m,z,rcond=None)[0]
            uv=inverse(m.T@m)
            r=z-m@a;alone=r@r
        else:a=np.array([]);alone=z@z
        assert min(alone,base)>rss-1.e-5
        assert abs((k[0]/s)**2-(alone-rss))<1.e-4
        def describe(a,name):
            u=A@a
            gray=u[3:7];heat=u[7:]
            f=gray+T*heat
            peak=np.max(abs(u))
            return {name+'_peak':peak,name+'_gray':np.max(abs(gray)),name+'_heat':np.max(abs(heat)),
                name+'_flux':np.max(abs(f)),name+'_moment':1.e3*(moment@f),
                **{name+'_'+str(i):a[i]for i in range(len(a))}}
        meta=dict(**lab,shape=shape,jitter=jitter,group=group,kind=kind,rank=len(W),terms=e)
        out.append(dict(**meta,K=1.e3*k[0],sd=1.e3*s,K0=1.e3*ref,sd0=1.e3*ref_sd,
              K_through=q@(m@a)/(q@q)*1.e3,linear=RSS(y,C,W),alone=alone,rigid=base,joint=rss,gain=base-rss,
              map_p=chi2.sf(base-rss,e)if e else 1.,speed=alone-rss,delta=alone-base,
              rigid_dof=len(W)-1,alone_dof=len(W)-e,joint_dof=len(W)-1-e,
              angle=(ref_sd/s),**describe(a,'solo'),**describe(k[1:],'joint')))
        if not e:continue
        # Check response to pure shifts and physically scaled intensity
        # contrasts. Basis mismatch is inherited from the independent grid.
        if bounds:
            amp=.10 if group=='gray'else .40
            for trial in ['clock','surface','together']:
                p=0. if trial=='surface'else CANDIDATE
                v=np.zeros(e)
                if trial!='clock':v[:]=amp
                if group=='mix':v[:4]*=.25
                shift=np.eye(len(y))[0]*p+A@v
                z0=W@(R@shift)
                a0=U@X.T@z0
                inject.append(dict(**meta,trial=trial,amp=amp,true_K=p*1.e3,
                    recovered=a0[0]*1.e3,bias=(a0[0]-p)*1.e3,apparent=(q@z0)/(q@q)*1.e3,
                    error=np.linalg.norm(X@a0-z0),map_bias=np.max(abs(a0[1:]-v))))
            if group!='mix':
                for limit in ([.025,.05,.10,.20,.50,1.]if group=='gray'else [.05,.10,.25,.5,1.]):
                    # Linearized physical bounds. For limits near unity
                    # also examine the change in the nuisance spectrum.
                    b0=finite_box(m,z,limit)
                    b1=finite_box(m,z,limit,q)
                    assert 2.*b0.cost+1.e-5>=2.*b1.cost and 2.*b1.cost+1.e-5>=rss
                    limits.append(dict(**meta,limit=limit,solo=2.*b0.cost,rigid=base,joint=2.*b1.cost,
                        delta=2.*b0.cost-base,speed=2.*(b0.cost-b1.cost),gain=base-2.*b1.cost,
                        K=1.e3*b1.x[0],K0=1.e3*ref,K_through=(q@(m@b0.x))/(q@q)*1.e3,
                        **describe(b0.x,'solo'),**describe(b1.x[1:],'joint')))
        for width in ([.025,.05,.10,.20]if group=='gray'else [.05,.10,.20,.40]):
            sg=np.full(e,width)
            if group=='mix':sg[:4]*=.25
            C0=np.eye(len(W))+(m*sg**2)@m.T
            G=inverse(C0)
            w=q@G@q;v=q@G@z
            sd=1./np.sqrt(w)
            d=1.+w*.25**2
            log=.5*(v*v*.25**2/d-np.log(d))
            refcheck=-.5*(z@G@z+np.linalg.slogdet(C0)[1])
            test=C0+np.outer(q,q)*.25**2
            correct=-.5*(z@np.linalg.solve(test,z)+np.linalg.slogdet(test)[1])-refcheck
            assert abs(correct-log)<1.e-6
            prior.append(dict(**meta,prior=width,K=1.e3*v/w,sd=1.e3*sd,post_K=1.e3*v*.25**2/d,post_sd=250./np.sqrt(d),
                    conditional=log,check_log=abs(correct-log),map_score=refcheck+.5*z@z))
    return out,limits,prior,inject
def RSS(y,C,W):
    z=W@y;return z@z
def solve_case(label='emp',pattern='basic'):
    dest=OUT/'summaries';dest.mkdir(exist_ok=True,parents=True)
    lists={k:[]for k in ['fit','bound','prior','inject','response']}
    modes=[((),.55)]
    if pattern=='basic':modes+=[((),1.),((0,1,2),.55),((10,13,14,16,17,19,20),.55),((0,1,2,3,4,5,7,8),.55)]
    if pattern=='omit':modes=[((h,),.55)for h in allowed(label)]
    for omit,cal in modes:
        x=star(label,omit,cal)
        main=not omit and cal==.55
        cases=[('full','one')]
        if main:
            cases+=[('no_low','one'),('overlap','one'),('full','two')]
            if label=='emp':
                cases+=[(k,'one')for k in ['no1','no2','no3']+['drop'+str(i)for i in range(22)]]
        for take,clock in cases:
            y,C,lab,R=extract(x,take,clock)
            for i,key in enumerate(KEYS):
                lists['response'].append(dict(**lab,parameter=key,value=y[i],sd=np.sqrt(C[i,i]),
                    **{'input_'+k:R[i,j]for j,k in enumerate(KEYS)}))
            settings=[('width',0.)]
            simple=take in ('full','no_low') and clock=='one'and pattern!='omit'
            if simple:settings+=[('both',0.),('fixed',0.),('moderate',0.),('width',.075),('width',.15)]
            for shape,jitter in settings:
                vals=fits(y,C,lab,R,x['moments'],shape,jitter,bounds=(simple and not jitter and shape in ('width','both')))
                for k,v in zip(['fit','bound','prior','inject'],vals):lists[k]+=v
            print(label,omit,cal,take,clock,round(lab['raw'],2),round(lab['raw_sd'],2),round(lab['check'],8),flush=True)
    for k,v in lists.items():
        if v:bg.save(dest/f'{k}_{label}_{pattern}.csv',v)
if __name__=='__main__':
    j=int(sys.argv[1]);options=sys.argv[2].split(',')
    solve_case(options[j],sys.argv[3] if len(sys.argv)>3 else 'basic')
