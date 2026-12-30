"""All weighted orbital states for the seven-night sum. No systematic
resampling. Keep velocity laws and possible planets on A separate.
A fixed lag is contrasted with two bracketing measurements of equal weight.
"""
from sum_dates import *
SL=(0.,1./24,1.,3.,7.,30.)
def stats(v,lag,method):
    # For symmetric bracketing take the actual mean parallax factor.
    i=LAGS.index(lag);j=LAGS.index(-lag) if method=='bracket' else i
    y=.5*(frames()[i,v]+frames()[j,v])
    t=(y[:,0]-y[:,0].mean())/365.25
    X=np.column_stack([np.kron(np.c_[t**0,t,t*t],np.eye(2)),y[:,1:].ravel()])
    Q=null_space(X.T).T
    assert len(Q)==2*len(v)-7
    if method=='after':
        np.testing.assert_allclose(Q.T@Q,design(v,lag,'quadratic')[1].T@design(v,lag,'quadratic')[1],atol=1.e-10)
    assert max(abs(Q@X).ravel())<1.e-8
    return i,j,Q
def run(case,rep,test=False):
    v=unpack(next(r['visits']for r in table(K/'choice_fixed.csv') if r['program']=='protected7'))
    v=list(v);n=len(v)
    base=table(H/f'plan_{case}_{rep}.csv')
    epoch=field('rawsegSpline')[0][0]
    original,xy=epochs('rawsegSpline')
    detailed=rep>=3 and case in ('target','response')
    times=LAGS if detailed else (0.,)
    pars=[(0.,'after')]
    if detailed:pars+=[(d,c) for d in SL[1:] for c in ['after','bracket']]
    grid={p:stats(v,*p) for p in pars}
    dates1=dates()[0][v]
    t=np.r_[original[:2],np.concatenate([dates1+s for s in times])]
    rows=[]
    if test:base=base[0::7]
    for r in base:
        key=r['key'];j=int(r['j'])
        info,=table(H/('orbit_'+key+'.csv'))
        assert int(info['j'])==j and int(info['rep'])==rep
        assert info['case']==stages[case][0] and info['profile']=='d50_s075' and info['law']==r['law']
        if 'nights' in info:assert int(info['nights'])==22
        check=0.
        with np.load(STORE/(key+'.npz'),allow_pickle=False) as f:
            w=f['w'].astype(float)
            assert np.all(w>=0.) and abs(w.sum()-1.)<1e-6
            w/=w.sum()
            pars0=dict(zip(f['fields'],f['y'].T));X=f['x']
            if 'nights' not in info:
                # The initial chains predate the nightly-deletion study.
                # Replay the current likelihood rather than infer a count.
                assert rep==0 and info['case'] in ('joint','fixed')
                from profile_orbit import Shape
                s=Shape(info['case'],r['law'],j)
                assert sum(s.retained)==len(s.rvb[0])==22
                ids=np.r_[w.argsort()[-5:],np.linspace(0,len(w)-1,20).astype(int)]
                expected=f['ll'][ids]
                check=max(abs(np.array([s.ll(X[h]) for h in ids])-expected))
                assert check<1.e-5,(key,check)
                print(key,'matched original likelihood',check,flush=True)
        totals={};maxerr=0.
        for a in range(0,len(w),768):
            sl=slice(a,a+768)
            post={label:z[sl] for label,z in pars0.items()}
            d,am,bm,err=predict(j,post,X[sl],epoch,t,xy)
            maxerr=max(maxerr,err)
            l=len(d)
            mt=post['mtot']*MJ;mb=post['mb'];mu=mb/mt
            wide=d+am-bm
            m=(post['frac']*(mb*(mt-mb)**2)**(1./3.) if j&2 else np.zeros(l))
            rel=d[:,:n]*1000.
            absA=(am-mu[:,None,None]*wide).reshape(l,len(times),n,2)*1000.
            rb=bm.reshape(l,len(times),n,2)*1000.
            for (lag,method),(p,q,Q) in grid.items():
                signal=(rel+.5*(absA[:,p]+absA[:,q])).reshape(l,-1)@Q.T
                delta=.5*(rb[:,p]+rb[:,q]).reshape(l,-1)@Q.T
                if lag==0.:
                    est=(1.-mu[:,None])*(wide[:,:n].reshape(l,-1)*1000.@Q.T)
                    assert np.max(abs(signal-delta-est))<1e-6
                targets=[('drawn',signal,np.ones(l,bool))]
                if case=='target':targets+=[('planet_copy',signal-delta,(m>0.)&(m<=13.))]
                for role,x,mask in targets:
                    id0=(lag,method,role)
                    a0=totals.setdefault(id0,np.zeros(6))
                    norm=rms(x)/np.sqrt(2.)
                    ok=w[sl]*mask
                    xp,yp,_=probabilities(len(Q))
                    a0+=np.r_[ok.sum(),[ok@np.interp(norm/s,xp,yp) for s in (15,20,30,50,100)]]
        for (lag,method,role),u in totals.items():
            assert u[0]>.05,(role,u)
            rows.append(dict(case=case,rep=rep,key=key,j=j,law=r['law'],truth=role,
                 lag=lag,method=method,n=len(w),ess=1./(w@w),logZ=info['logZ'],sigma=info['error'],
                 prob=r['prob'],accepted=u[0],error=maxerr,
                 **{'s'+str(e):v/u[0] for e,v in zip((15,20,30,50,100),u[1:])}))
    if not test:out('strata_'+case+'_'+str(rep),rows)
    print(case,rep,len(rows),max(r['error'] for r in rows),rows[0]['s30'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':run('target',3,True)
    else:
        i=int(os.environ['SLURM_ARRAY_TASK_ID'])
        run(list(stages)[i%len(stages)],i//len(stages))
