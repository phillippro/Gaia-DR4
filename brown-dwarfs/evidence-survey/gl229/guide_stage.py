"""Optional second importance-resampling step for the Gl 229 Ba/Bb motion test.

The first (two-body) proposal in bridge_pair is cheap but a poor approximation
for some triples. At each outer draw, use one integration near a conditional
Ba/Bb solution to approximate the response of closure phase and velocities.
Apply an approximate binary-orbit correction for that perturbation. Average
the wide imaging term over unknown passbands and dates for screening. Carry
the exact selection correction through to the fresh posterior calculation.
The final likelihood uses the unmodified models, including interactions.
"""
import balanced as a,bridge_pair as bp,common_error as cm,history as hist
from bridge_pair import np,sys,TAU,time,logsumexp,qmc
from unittest.mock import patch
from pathlib import Path
D=bp.D/'guide'
def tilted(series):
    # A conservative mixture protects unlikely scores from losing support.
    s=np.asarray(series,float)
    assert np.isfinite(s).all()
    ref=np.percentile(s,80.)
    w=.78*bp.dy.probability(.60*np.clip(s-ref,-16.,8.))+.22/len(s)
    assert min(w)>0. and abs(w.sum()-1.)<1.e-11
    return w
def resample(rng,p,b):
    n=len(p)
    ix=bp.dy.resamp(p,b,rng)
    return ix,-np.log(p[ix]*n)
def analytic():
    rng=np.random.default_rng(78552276)
    n=199
    pilot=rng.normal(0,3,n);exact=.7*pilot+rng.normal(0,.6,n)
    u=rng.normal(0,1,n);q=tilted(pilot)
    # Identity for any final integrand, with and without stage one.
    for score in [exact,exact+u]:
        y=np.exp(score);a=y.mean()
        np.testing.assert_allclose(np.sum(q*y/(q*n)),a,rtol=1.e-12)
        est=[]
        for _ in range(1024):
            r,j=resample(rng,q,124)
            est.append(np.exp(score[r]+j).mean())
        assert abs(np.mean(est)/a-1.)<.01
        print('check normalized',np.mean(est)/a,flush=True)
def pilot(rng,p,mix,ph,rv,m,outer,mode,limit=2500):
    tic=time.time()
    u=outer;n=len(u['sel']);k=m.nw+7*mode
    sh=np.zeros((n,p.dim))
    X=u['X'];plx=u['plx'];mg=u['mass'];tot=u['total'];V=u['wide']
    state=np.stack([bp.snapshot(o,t,m.ref) for o,t in zip(u['sat'],tot)])
    G=bp.guide(p,mix.center)
    avg=mix.center
    dm=mix.x[:,6]-avg[6]
    sd=(mix.w@(dm**2))**.5
    slope=(mix.w*dm)@mix.x/sd**2
    Y=avg+np.clip(mg-avg[6],-4.*sd,4.*sd)[:,None]*slope
    Y[:,6]=mg
    assert np.isfinite(Y).all()
    # All angular and period parameters remain in their prior ranges.
    inside=bp.cube(p,Y)
    assert np.all((inside>=0.)&(inside<=1.))
    mass=-.5*((mg-avg[6])/sd)**2
    cp=np.zeros(n)
    vel=np.zeros((n,len(bp.tr)))
    com=np.zeros_like(vel);original=np.zeros_like(vel)
    valid=np.ones(n,bool)
    for i in range(n):
        y=Y[i]
        z0=bp.orbit(y,p.allt)
        original[i]=z0[p.nt:,2]
        try:triple=bp.observed(p,y,plx[i],tot[i],state[i],V[i])
        except (bp.rebound.Encounter,bp.rebound.Escape):
            valid[i]=False
            continue
        z1=bp.flatten(y,triple)-bp.deterministic(p,y)
        shift=G@z1
        shift[[6,7,10]]=0.
        if np.max(abs(shift))>.5 or np.any((inside[i]+shift<0.)|(inside[i]+shift>1.)):
            valid[i]=False
            continue
        sh[i]=shift
        proxy=p.transform(inside[i]+shift)
        z=bp.orbit(proxy,p.allt)
        # First-order transport. No data likelihood in the final weights
        # is ever evaluated at these predictors.
        pos=triple[0]+z[:p.nt,:2]-z0[:p.nt,:2]
        v=triple[1]+z[p.nt:,2]-z0[p.nt:,2]
        cp[i]=-.5*(p.cp(p.cparg(proxy,pos),proxy[9])-p.cp(p.cparg(y,z0[:p.nt]),y[9]))[p.live].sum()
        vel[i]=v;com[i]=triple[2]
        if not i%limit:print('pilot',i,n,time.time()-tic,flush=True)
    # Invalid guided approximations still have positive selection probability.
    # Use a harmless two-body pilot velocity before replacing their scores.
    vel[~valid]=original[~valid]
    image=np.empty(n);delta=np.empty(n)
    grid=qmc.Sobol(10,scramble=True,seed=rng).random_base2(3)
    for j in range(0,n,256):
        s=slice(j,j+256)
        C=hist.matrices(ph,X[s],k)
        new=(grid[None]+rng.random((len(Y[s]),1,10)))%1.
        pos=hist.inner(Y[s],plx[s],ph.ti+new-.5)
        d=u['im0'][s]+u['cb'][s]-ph.raw['xy']
        image[s]=hist.integrated(C,d,pos,Y[s],nquad=12)-u['logold'][s]
        delta[s]=rv.solve(vel[s],com[s])[0]-rv.solve(original[s],V[s]*0.)[0]
    score=mass+cp+image+delta+u['stage']
    score[~valid]=np.percentile(score[valid],10.)
    print('screen',n,sum(valid),np.percentile(score,[10,50,90,95,99]),time.time()-tic,flush=True)
    data=dict(guide=score,guide_image=image,guide_cp=cp,guide_velocity=delta,guide_mass=mass,guide_good=valid)
    return data,state,sh
def sample(kind,m,r,idx,b,factor,expand,test):
    assert kind in ('base','shared') and bp.SUFFIX=='_all_bary'
    a.configure(m,r,1)
    old=bp.firststage
    step={}
    def work(rng,model,p,mix,ph,rv,j,part,rep,sat,n,B):
        assert j==m and rep==r and sat and b==B
        N=int(b*expand)
        assert n==N*factor
        u,Z,eff=old(rng,model,p,mix,ph,rv,j,part,rep,sat,N*factor,N)
        diag,S,sh=pilot(rng,p,mix,ph,rv,model,u,j)
        prob=tilted(diag['guide'])
        sel,corr=resample(rng,prob,b)
        z={k:v[sel] for k,v in {**u,**diag}.items()}
        z['guide_indices']=sel
        z['guide_correction']=corr
        z['stage']+=corr
        step['states']=S[sel];step['shift']=sh[sel]
        np.testing.assert_allclose(np.exp(z['stage']-u['stage'][sel])*N*prob[sel],1.,atol=1.e-11)
        stats=dict(kind=kind,mode=m,rep=r,it=idx,n1=N*factor,n2=N,b=b,ess1=eff,ess2=1./(prob@prob),
                   max2=prob.max(),used2=len(np.unique(sel)),ok=diag['guide_good'].sum())
        D.mkdir(exist_ok=True)
        bp.write('guide_info_%s_%d_%d_%d'%(kind,m,r,idx),[stats])
        if test:
            assert np.max(abs(step['shift'][:,[6,7,10]]))==0.
            for l in range(5):
                check=bp.snapshot(z['sat'][l],z['total'][l],model.ref)
                np.testing.assert_allclose(check,step['states'][l])
                z0=p.transform(bp.cube(p,mix.center)+step['shift'][l])
                np.testing.assert_allclose(z0[6],mix.center[6])
        return z,Z,eff
    def geo(model,p,mix,outer,sat):
        assert sat
        return step.pop('states'),step.pop('shift')
    with patch.object(bp,'firststage',work),patch.object(bp,'geometry',geo):
        assert int(factor*expand)==factor*expand
        bp.run(kind,m,r,1,idx,b,int(factor*expand))
    hist.analyses(hist.name(kind,m,r,1,idx))
def task(i,b,idx,expand,test=False):
    r,m=divmod(i,2)
    if test:
        import phase_orbit as po
        analytic()
        folder=bp.D.parent/'outputs'/'guide_check'
        folder.mkdir(parents=True,exist_ok=True)
        bp.saved=cm.saved=hist.saved=po.R=bp.R=hist.R=cm.R=folder
    for kind in ('base','shared'):sample(kind,m,r,idx,b,8,expand,test)
    cm.work('base',m,r,1,idx)
    print('complete',m,r,idx,flush=True)
if __name__=='__main__':
    task(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),sys.argv[5]=='test')

