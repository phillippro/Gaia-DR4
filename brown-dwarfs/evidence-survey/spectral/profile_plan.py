"""Conditional observing designs, 2027. Start only from the 22 nights with
line shapes. Jointly draw velocities, sky motion of B relative to A, velocity
of A, line-shape response and calibration realizations. Keep the same orbit
for all observables in each draw. No future measurements enter the forecast.
"""
from profile_forecast import *
from attach_sky import predict,epochs
from scipy.special import logsumexp
import hashlib
from pathlib import Path
dest=D.parent/'outputs'/'joint_plan'
stages={'response':('joint',0),'shift':('fixed',1),'coupled':('joint',1),
        'target':('joint_target',1),'steady':('fixed',0)}
def dates():
    rows=read('design_dates')
    q=column(rows,'bjd');v=column(rows,'berv')
    assert len(q)==15 and np.all(np.diff(q)>10.)
    return q,v
def profile_file(case,r):return dest/f'{case}_{r}.npz'
def plan(case,rep,n,test=False):
    dest.mkdir(exist_ok=True,parents=True)
    tag,sat=stages[case]
    t,e,y,C=field('rawsegSpline');m=len(y)
    t0,vel=dates();t=np.r_[t[:m],t0];e=np.r_[e[:m],vel]
    time,xy=epochs('rawsegSpline');time=np.r_[time[:2],t0]
    T,u,b,M,Q=tables('d50_s075');a,G=poly(b,M,Q)
    np.testing.assert_allclose(T,t[:m],atol=1.e-6,rtol=0.)
    rng=np.random.default_rng(3131405+rep*31+list(stages).index(case))
    paths=[];z=[];records=[]
    for j in (2*sat,2*sat+1):
        for k,law in enumerate(names):
            key=f'{tag}_{law}_{j}_{rep}'
            entry,=csv.DictReader(open(H/('orbit_'+key+'.csv')))
            assert float(entry['check'])<1.e-5
            paths.append((j,k,law,key))
            z.append(float(entry['logZ']))
    w=np.exp(np.array(z)-logsumexp(z))
    count=np.diff(np.r_[0,np.floor(np.cumsum(w)*n+rng.random()).astype(int)])
    if test:count[:]=6
    assert len(w)==14 and (sum(count)==n or test)
    blocks=[]
    for (j,k,law,key),num,p in zip(paths,count,w):
        d=dict(case=case,sat=sat,rep=rep,key=key,j=j,law=law,n=num,prob=p)
        records.append(d)
        if not num:continue
        with np.load(STORE/(key+'.npz'),allow_pickle=False) as f:
            W=f['w']
            ii=np.searchsorted(np.cumsum(W/W.sum()),(np.arange(num)+rng.uniform())/num)
            pars=dict(zip(f['fields'],f['y'][ii].T))
            X=f['x'][ii]
            d.update(ess=1./(W@W),unique=len(np.unique(ii)))
        maxerr=0.
        for start in range(0,num,256):
            sl=slice(start,start+256)
            post={q:value[sl] for q,value in pars.items()}
            v,o=post['slopeEven'],post['slopeOdd']
            basis=np.column_stack([np.ones(len(v)),v,o,v*v,v*o,o*o])
            mu=basis[:,:3]@a.T
            V=(basis@G.reshape(-1,6).T).reshape(-1,m,m)
            xx,cc=projection(b,M,Q,[v[0],o[0]])
            assert max(abs(xx-mu[0]))<1.e-7 and np.max(abs(cc-V[0]))<1.e-7
            out,err,check=compute(tag,law,sat,(t,e,mu,V),post,test)
            sky,ra,rb,ep=predict(j,post,X[sl],t[0],time,xy)
            pp=np.column_stack([post[name] for name in ['east','north','ve','vn','plx','z','vz','mtot']])
            wide,lp,_=kepler(t0,pp)
            assert np.max(abs(sky+ra-rb-wide[:,:,:2]))<1.e-6
            primary=-wide[:,:,2]*(post['mb']/(MJ*post['mtot']))[:,None]
            if j&1:
                h=18 if j&2 else 11
                q=X[sl,h:h+7];phase=q[:,6];warg=q[:,5]*TAU
                g=post['Ka'][:,None]*np.c_[np.cos(warg),-np.sin(warg)]
                elem=np.c_[post['Pa'],v*0,post['ea'],phase,v*0]
                primary+=motion(t0-P0,elem,g,post['ciA'],q[:,4]*TAU,'E',True)
            if tag=='joint_target':
                assert ((out['P']>=150.)&(out['P']<=200.)&(post['frac']>.014999)).all()
            maxerr=max(maxerr,err,check,ep)
            L=np.linalg.cholesky(out['cov']+np.eye(len(t0))*1.e-8)
            I,J=np.tril_indices(len(t0))
            delta=lambda x:x-x[:,:1]
            blocks.append(dict(mean=out['mean'],L=L[:,I,J],P=out['P'],K=out['K'],jitter=out['jitter'],
                    east=1000.*delta(sky[:,:,0]),north=1000.*delta(sky[:,:,1]),
                    star=delta(primary),star_jitter=post['Ja'],even=v,odd=o,model=np.full(len(v),j),law=np.full(len(v),k)))
        d['err']=maxerr
    combined={k:np.concatenate([p[k] for p in blocks]) for k in blocks[0]}
    assert all(np.isfinite(x).all() for x in combined.values())
    assert not test or len(combined['P'])==84
    print(case,rep,len(combined['P']),max(d.get('err',0.) for d in records),flush=True)
    if not test:
        np.savez_compressed(profile_file(case,rep),**combined,t=t0,logz=logsumexp(z)-np.log(len(z)))
    save('profiles/plan_'+('check_' if test else '')+case+'_'+str(rep)+'.csv',records)

if __name__=='__main__':
    i=int(sys.argv[1]);test=sys.argv[2]=='check'
    rep,t=divmod(i,len(stages))
    plan(list(stages)[t],rep,84 if test else int(sys.argv[2]),test)
