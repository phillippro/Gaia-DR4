"""Test fixed calendars on new random sky orbits and measurement errors.
All simulations for one target travel together to retain paired comparisons.
"""
from absolute_modes import *
from absolute_search import calibration,frequencies,peaks
import time
def ensemble(index,test=False,contrast=False):
    project,reference=projection,ref_positions
    if contrast:
        from contrast import project,reference
        assert KEYS[index]=='206893'
    start=time.perf_counter()
    k=KEYS[index]
    count=8192
    data,meta=read_draws(k,count)
    alt,extra=otherdata(k,count)
    reps=sorted({j for j,a in data})
    with (D/'inputs'/'sum_extended.csv').open()as fp:
        dates=list(csv.DictReader(fp))+CAL
    checks=[];trials=[];operators=[];anchors={}
    plans=[('three',0),('mix3',0),('mix4',0),('span3',0),('span4',0),('three',1),('mix3',1),('mix4',1)]
    if test:plans=[p for p in plans if p[0] in ('three','mix4')]
    for i,(plan,season) in enumerate(plans):
        rows=[r for r in dates if r['hd']==k and r['program']==plan]
        assert len(rows)==16
        R,t,d=project(rows,'sync',season)
        states={h:reference(g,t,d,R)[0] for h,g in data.items()}
        other={h:reference(g,t,d,R)[0] for h,g in alt.items()}
        for rep in (reps[:1] if test else reps+([-1] if alt and not season else [])):
            # Never use held-out old solutions or alternative stellar
            # reductions to choose nuisance directions, times or cutoffs.
            train=np.vstack([x for (j,a),x in states.items() if j!=rep])
            center,U,worst,typical=remove(train,5.)
            Q=U.T@R
            ndf=len(Q)
            expected=25+int(contrast)-2*season*(len(set(r['season']for r in rows))-1)
            assert len(R)==expected and ndf>=4
            base=dict(hd=k,plan=plan,rep=rep,season=season)
            if not test and not season:
                for z,vec in enumerate(Q):
                    operators.append(dict(**base,df=ndf,n_modes=len(R)-ndf,row=z,train_cap=5.,
                        mean=(U.T@center)[z],**{f'c{j:02d}':v for j,v in enumerate(vec)}))
            seed=3171484+int(k)*293+(rep+1)*431+i
            freq,G,info=calibration(k,plan,rep,t,Q,test,seed)
            info.update(season=season,seed=seed,n_modes=len(R)-ndf,max_train=worst)
            for star in (0,1):
                g=data[rep,star] if rep>=0 else alt[star]
                predictions=states[rep,star]if rep>=0 else other[star]
                residual=(predictions-center)@U
                # New orbital angles, fitted old solutions, and raw E,N
                # errors. Copy exactly the same random numbers across dates.
                offset=675309+int(k)*91+(rep+1)*29+star
                rng=np.random.default_rng(offset)
                raw=rng.normal(size=(count,32))
                random_period=np.exp(rng.uniform(np.log(60.),np.log(650.),size=count))
                sigma=30.
                s=np.sqrt(2.)*sigma
                threshold=info['single']+5./s
                strict=info['multi']+5./s
                lim=ncx2.isf(.01,ndf,(5./s)**2)
                z0=raw@Q.T+residual/s
                peak,_=peaks(z0,freq,G)
                row=dict(**info,star=star,sigma=sigma,draw_seed=offset,n=count,
                         test99=np.quantile(norm(residual),.99),beyond=int(sum(norm(residual)>5.)),
                         fp=int(sum(peak>threshold)),fp14=int(sum(peak>strict)))
                checks.append(row)
                injection=[171.4,random_period]if test else [*PER,random_period]
                for p,sig,copy,mask,factor,mb,alpha,err in cells(t,d,Q,g,rng,injection):
                    assert np.max(np.abs(copy))<1.e-8
                    tag='band' if np.ndim(p) else str(p)
                    for mass in ([.4]if test else [.4,1.]):
                        good=mask&(mass<=mb/11.)
                        pair=good&(mass*factor<=13.)
                        u=z0+mass*sig/s
                        Z,nu=peaks(u,freq,G)
                        flag=Z>threshold;all14=Z>strict
                        right,window,hh=frequencies(nu,p,np.ptp(t))
                        solved=right&flag;solved14=right&all14
                        key=(season,rep,star,tag,mass)
                        if plan=='three':anchors[key]=(good,pair,solved,solved14)
                        valid,mat,first,A14=anchors[key]
                        assert np.array_equal(valid,good) and np.array_equal(mat,pair)
                        def num(r):return int(np.count_nonzero(r&good))
                        def twin(r):return int(np.count_nonzero(r&pair))
                        trials.append(dict(**base,star=star,period=tag,mass=mass,n=count,
                            kept=int(good.sum()),matched=int(pair.sum()),energy=num(norm(u)**2>lim),
                            flag=num(flag),flag14=num(all14),right=num(solved),right14=num(solved14),
                            alias=num(window&flag),harmonic=num(hh&flag),stellar=twin(peak>threshold),
                            stellar14=twin(peak>strict),twin_right=twin(solved),twin_flag=twin(flag),
                            wins=num(solved&~first),losses=num(~solved&first),wins14=num(solved14&~A14),
                            losses14=num(~solved14&A14)))
            print(k,plan,season,rep,len(trials),round(time.perf_counter()-start,1),flush=True)
    label=('apilot_'if test else 'alias_')+k
    if contrast:label='contrast_'+label
    store0(label+'_tests',checks);store0(label+'_trials',trials)
    if operators:store0(label+'_transform',operators)
if __name__=='__main__':ensemble(int(os.environ['SLURM_ARRAY_TASK_ID']),sys.argv[1]=='check')
