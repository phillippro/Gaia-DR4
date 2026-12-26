"""Measure the fixed-period offset's transfer and response on the existing stars."""
from offset_training import *
from outer_archive import outer_stars
from offset_controls import star_draws
from preserve_point import direct
from audit_geometry import direct as sky
from offset_target import mix,project
import packets

def pool(p):
    if any(not (UP/b/'cache'/(sid+'.csv')).exists()
           for b in ('observation','outer') for sid in st.table('roster',UP/b).query("status=='included'").source_id):
        packets.validate(expand=True)
    stars=[p.stars[i] for i in p.train]+[p.stars[i] for i in p.test]+st.cohort()+outer_stars()+[st.tau_star()]
    assert len(stars)==len(set(s.sid for s in stars))==183
    return stars

def stats(df,x,ref,sample,group,mask):
    ix=np.flatnonzero(mask)
    vals=x['score'][:,ix]
    base=ref['score'][:,ix]
    gain=base-vals
    J=star_draws(df.iloc[ix])
    def boot(v):
        return np.take_along_axis(v[1:],J,axis=1)
    q=gain[0]
    lo,hi=st.interval(np.median(boot(gain),axis=1))
    m,n=st.interval(np.median(q[J],axis=1))
    # Same bounded divisor for every comparison, from the two endpoints of the new rule.
    D=x['norm'][:,ix]
    scaled=(base**2-vals**2)/D
    a,b=st.interval(boot(scaled).mean(1))
    return dict(sample=sample,group=group,n=len(ix),improved=(q>0).sum(),median=np.median(q),joint_low=lo,joint_high=hi,
          eval_low=m,eval_high=n,loss_gain=scaled[0].mean(),loss_low=a,loss_high=b)

def evaluate(points_only=False):
    lock()
    p=st.original()
    stars=pool(p)
    info=st.table('comparison_stars')
    train={p.stars[i].sid:i for i in p.train}
    assert len(train)==58
    protected=eg.read('preserve_point')
    ordinary=eg.read('offset_point')
    old=eg.read('offset_controls')
    if not points_only:
        draws=eg.read('preserve_draws')
        unprotected=eg.read('offset_draws')
    checks=[];rows=[];report=[]
    frames={};fixed={}
    rng=np.random.default_rng(2026122627)
    for s in stars:
        A=eg.wave(s.a,eg.DAYS)[0]
        B=make(s)
        F,D=preserve(s,B[0])
        distance=np.max(abs(D@A))
        addition=590*A@eg.projected(*rng.uniform(0.,180.,3))
        assert distance<1.e-8
        J=np.column_stack([np.ones(len(A)),s.X,A])
        singular=np.linalg.svd(J,compute_uv=False)
        checks.append(dict(source_id=s.sid,training=s.sid in train,tau=s.sid==st.TAU,
            n=len(A),max_abs_wave=distance,injected_change=np.max(np.abs(D@addition)),
            largest_weight=np.linalg.norm(D,axis=1).max(),full_condition=singular[0]/singular[-1]))
        if s.sid not in train and s.sid!=st.TAU:
            frames[s.sid]=F
            fixed[s.sid]=B
    eg.save('preserve_identity',checks)
    assert max(c['injected_change'] for c in checks)<1.e-5
    print('Verified projection on all',len(checks),'stars. Worst injected shift',max(c['injected_change'] for c in checks))
    control={s.sid:s for s in stars if s.sid in frames}
    for m,key in enumerate(st.METHODS):
        df=info.query('method==@key').set_index('source_id').loc[list(control)].reset_index()
        df.loc[df.tier=='screened_RV','tier']='screened'
        assert len(df)==124 and not set(df.source_id)&set(train)
        w=protected.query("loss_stars=='all' and method==@key").fraction.to_numpy()
        a=ordinary.query("loss_stars=='all' and method==@key").fraction.to_numpy()
        if not points_only:
            w2=draws.query("method==@key").fraction.values
            a2=unprotected.query("method==@key").fraction.values
            eg.check([w2[0],a2[0]],[w[0],a[0]])
            w,a=w2,a2
        b=st.coefs(m,'visits')[:len(w)]
        y=np.stack([moments(control[z],frames[z],m,b) for z in df.source_id],axis=1)
        tests={'fixed':dict(score=np.sqrt(loss(y,0.))),
               'partial':dict(score=np.sqrt(loss(y,w[:,None])),norm=loss(y,0.)+loss(y,1.)),
               'full':dict(score=np.sqrt(loss(y,1.)))}
        del y
        q=np.column_stack([np.sqrt(loss(moments(control[z],fixed[z],m,b),a)) for z in df.source_id])
        tests['ordinary']=dict(score=q)
        eg.check(tests['fixed']['score'][0],df.cv_visits)
        orig=old.query("method==@key").set_index('source_id').loc[df.source_id]
        eg.check(tests['ordinary']['score'][0],orig.cv_partial)
        for j,z in enumerate(df.source_id):
            s=control[z]
            obs=s.y[:,m]-s.corr(b[0])
            e=direct(s,m,obs,s.X,w[0])
            eg.check(eg.rms(e),tests['partial']['score'][0,j])
        q=df[['source_id','hip_id','batch','tier','side']].assign(method=key,fraction=w[0])
        for name,val in tests.items():q['cv_'+name]=val['score'][0]
        rows.append(q)
        print(key,'median gain vs fixed on 99',np.median((q.cv_fixed-q.cv_partial)[q.batch!='original']),
            'improved',np.sum((q.cv_fixed>q.cv_partial)&(q.batch!='original')),flush=True)
        if points_only:continue
        for sample,mask in [('original',df.batch=='original'),('adjacent',df.batch=='adjacent'),('outer',df.batch=='outer'),('new',df.batch!='original')]:
            for g in (['all','screened','orbit','caution','blue','red'] if sample=='new' else ['all']):
                for name in ('fixed','ordinary','full'):
                    report.append(dict(method=key,reference=name,**stats(df,tests['partial'],tests[name],
                        sample,g,mask&((g=='all')|(df.tier==g)|(df.side==g)))))
    eg.save('preserve_controls',pd.concat(rows,ignore_index=True))
    if not points_only:
        eg.save('preserve_tests',report)
        print(pd.DataFrame(report).query("sample=='new' and group=='all'").round(4).to_string(index=False))

def injections(points_only=False):
    d=st.tau_star()
    X=d.X
    A=eg.wave(d.a,eg.DAYS)[0]
    rng=np.random.default_rng(2026122604)
    n=1024
    T=sky(d.a,eg.DAYS,1.,np.arccos(rng.uniform(-1,1,n)),*rng.uniform(-np.pi,np.pi,(2,n)))
    T=np.vstack([T,-T])
    F,D=preserve(d)
    L=eg.cross_operator(X,d.g)
    eg.check(D@T.T,0.,1e-8)
    F9=make(d,A)
    out=[];summary=[]
    previous=eg.read('preserve_scores').set_index('method')
    z=np.random.default_rng(23122531).integers(d.st.groups,size=(st.BOOT,d.st.groups))
    ind=np.eye(d.st.groups)[d.g-1]
    counts=ind.sum(0)[z].sum(1)
    def grouped(e):
        return np.sqrt(np.take_along_axis(e[1:]**2@ind,z,axis=1).sum(1)/counts)
    for m,key in enumerate(st.METHODS):
        w=eg.read('preserve_point').query("loss_stars=='all' and method==@key").fraction.values
        if not points_only:w=eg.read('preserve_draws').query("method==@key").fraction.values
        b=st.coefs(m,'visits')[:len(w)]
        def err(G):return mix(*(st.errors(E,d,b,m) for E in G),w[:,None])
        no=err(F)
        free=err(F9)
        baseline=eg.rms(no[0])
        after=eg.rms(free[0])
        eg.check([baseline,after],previous.loc[key,['no_orbit','free_orbit']].astype(float))
        if not points_only:
            lo,hi=st.interval(grouped(no)-grouped(free))
            summary.append(dict(method=key,fraction=w[0],no_orbit=baseline,free_orbit=after,gain=baseline-after,
                   low=lo,high=hi))
        for alpha in [590.,350.]:
            injected=no[0]+alpha*(T@L.T)
            y=d.y[:,m]-d.corr(b[0])+alpha*T[0]
            eg.check(injected[0],direct(d,m,y,X,w[0]))
            eg.check(free[0],direct(d,m,y,np.c_[X,A],w[0]))
            gains=np.sqrt(np.mean(injected**2,1))-after
            out.append(dict(method=key,fraction=w[0],alpha=alpha,n=len(T),pairs=n,improve=np.sum(gains>0.),
                        positive_share=np.mean(gains>0.),median_gain=np.median(gains),p05=np.quantile(gains,.05),p95=np.quantile(gains,.95)))
    eg.save('preserve_injections',out)
    if not points_only:eg.save('preserve_target',summary)
    print(pd.DataFrame(out).round(4).to_string(index=False))
if __name__=='__main__':
    points='--points' in sys.argv
    injections(points)
    evaluate(points)
