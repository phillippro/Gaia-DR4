"""Nuisance-projected sum on 14 systems. Learn only from the older data.
Remove wide modes before satellite injections. Validate on separate
integrations, and when possible an alternate reduction or sampler.
"""
from absolute_screen import *
ALT=dict(zip(('206893','4747','984','190406','182488','72946','13724'),
 ('mapfit_archive206_adapt','mapfit_cal_main','mapfit_h984_main','mapfit_hr7672_adapt','third','mapfit_h72946_adapt','supplement')))
def otherdata(k,n):
    if k not in ALT:return {},[]
    data={};meta=[]
    m=Model(k)
    for a in (0,1):
        seed=int(k)*13+71301817+a*911
        x,v,w,z,zz,ee=load(k,a,[ALT[k]])
        assert len(zz)==(1 if k=='182488' else 3)
        ix=resamp(w,n,np.random.default_rng(seed))
        X=x[ix];V=v[ix]
        np.testing.assert_allclose(X[:,m.nw-1],V[:,7])
        np.testing.assert_allclose(X[:,m.nw-4 if m.known else m.nw-3],V[:,4])
        data[a]=dict(m=m,x=X,h=HOSTS[a],v=V)
        meta.append(dict(hd=k,star=a,folder=ALT[k],count=len(zz),seed=seed,ess=ess(w),nn=len(w),
                       n=n,sampled=len(set(ix)),mass=np.median(V[:,5]),axis=np.median(V[:,0])))
    return data,meta
def remove(train,cap):
    center=train.mean(0)
    y=train-center
    vals,U=np.linalg.eigh(y.T@y/len(y))
    v=y@U
    left=np.max(np.sqrt((v*v).cumsum(1)),0)
    n=int((left<=cap).sum())
    assert n>=3,(n,v.shape,cap,left)
    Q=U[:,:n]
    np.testing.assert_allclose(Q.T@Q,np.eye(n),atol=1e-11)
    assert max(norm(y@Q))<=cap+1.e-7
    return center,Q,left[n-1],np.sqrt(np.maximum(vals[:n],0.).sum())
def cutgrid(df,s,cap):
    c=ncx2.isf(.01,df,(cap/s)**2)
    assert abs(ncx2.sf(c,df,(cap/s)**2)-.01)<1e-8
    r=np.sqrt(c);x=np.linspace(0.,r+15.,20001)
    y=survival(c,x,df)
    h=np.linspace(.00021,r+14.31,364)
    er=max(abs(survival(c,h,df)-np.interp(h,x,y)))
    assert er<1.e-6
    return c,x,y,er
def run(index,pilot):
    k=KEYS[index];tag=('mcheck_' if pilot else 'mode_')+k
    n=512 if pilot else 8192
    data,meta=read_draws(k,n);extras,alt=otherdata(k,n)
    if alt:store0(tag+'_alternate',alt)
    checks=[];results=[];pred=[]
    raw=[r for r in CAL if r['hd']==k]
    reps=sorted(set(i for i,a in data))
    calendars=[('three',0),('two',0),('three',1)]
    if pilot:calendars=calendars[:1]
    configs=[(p,5.,s) for p,s in calendars]
    if not pilot:configs.extend([('three',10.,0),('three',20.,0)])
    for program,cap,season in configs:
        rows=[r for r in raw if r['program']==program]
        R,t,d=projection(rows,'sync',season)
        full={p:ref_positions(g,t,d,R)[0] for p,g in data.items()}
        control={p:ref_positions(g,t,d,R)[0] for p,g in extras.items()}
        for rep in reps+([-1] if control and cap==5. and not season else []):
            train=np.vstack([x for (j,a),x in full.items() if j!=rep])
            center,U,worst,typical=remove(train,cap)
            Q=U.T@R
            df=len(Q)
            label=dict(hd=k,program=program,season=season,rep=rep,train_cap=cap,df=df,n_modes=len(R)-df)
            # Keep a final coordinate transform for reproducibility. A row
            # multiplies consecutive E,N summed positions in microarcseconds.
            if not pilot and cap==5. and not season:
                for a,b in enumerate(Q):
                    pred.append(dict(**label,row=a,mean=(U.T@center)[a],
                        **{'c%02d'%j:(b[j] if j<len(b) else '') for j in range(32)}))
            tests={s:cutgrid(df,np.hypot(*s),cap)for s in ([(30,30)] if pilot else PREC)}
            for a in (0,1):
                if rep==-1:
                    g=extras[a];residual=(control[a]-center)@U
                else:
                    g=data[rep,a];residual=(full[rep,a]-center)@U
                norm0=norm(residual)
                for (ae,re),(cut,x,y,err) in tests.items():
                    s=np.hypot(ae,re)
                    tail=survival(cut,norm0/s,df)
                    checks.append(dict(**label,star=a,sA=ae,sR=re,train_max=worst,train_rms=typical,
                        test_med=np.median(norm0),test_99=np.quantile(norm0,.99),
                        outside=np.mean(norm0>cap),interp=err,cut=cut,fp=tail.mean(),tailmax=tail.max()))
                if cap!=5. and not pilot:continue
                rng=np.random.default_rng(740913+101*index+7*rep+a)
                for per,sig,copy,mask,factor,mb,alpha,err in cells(t,d,Q,g,rng,[100.,171.4] if pilot else PER):
                    assert np.max(abs(copy))<1.e-6
                    for mass in ([.4,1.] if pilot else MASS):
                        good=mask&(mass<=mb/11.)
                        both=good&(mass*factor<=13.)
                        pr=norm(residual+mass*sig)
                        q=dict(**label,star=a,period=per,mass=mass,n=n,hill=int(mask.sum()),
                            accepted=int(good.sum()),shared=int(both.sum()),alpha=np.median(alpha)*mass,
                            twin=np.median(factor)*mass,check=err)
                        for (ae,re),(cut,x,y,err) in tests.items():
                            s=np.hypot(ae,re)
                            b=np.interp(pr/s,x,y)
                            c=np.interp(norm0/s,x,y)
                            def avg(z,ok):return float(z[ok].mean()) if ok.any() else ''
                            results.append(dict(**q,sA=ae,sR=re,all_B=b.mean(),
                                valid_B=avg(b,good),same_B=avg(b,both),same_A=avg(c,both)))
        print(k,program,cap,season,len(results),flush=True)
    store0(tag+'_nulls',checks);store0(tag+'_rates',results)
    if pred:store0(tag+'_projection',pred)
if __name__=='__main__':run(int(os.environ['SLURM_ARRAY_TASK_ID']),sys.argv[1]=='check')
