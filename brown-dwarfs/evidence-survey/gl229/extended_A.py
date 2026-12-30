"""Propagate the extended A spectra and the stellar covariance through
the complete independent Ba/Bb calculation. Modes 5,6 use the line-by-line
HARPS extraction, ESPRESSO, Lick and other survey velocities, with a 28.9 d
damped activity covariance and FWHM. Modes 7,8 also integrate the annual
harmonics. Each pair contrasts no A planet to a 120–124 day stellar planet.
The inner mass, unresolved images and absolute A orbit are always linked.
"""
import os
assert os.environ.get('BD_LINKS')=='activity'
import bridge_pair as bp,history as hist,coherent as dyn,common_error as cm
from bridge_pair import *
import stellar
mapping=[(25,0),(25,1),(26,0),(26,1)]
def activate(mode):
    setting,model=mapping[mode-5]
    assert mode>=5
    old=dy.Model
    d=stellar.choose(setting)
    # Locked stellar inputs from the corresponding standalone nested runs.
    for col,y in dy.config(K).items():
        if col in ['tr','yr','er','ins','ii','j0','jprior']:continue
        np.testing.assert_equal(d[col],y)
    def primary(k):
        assert k==K
        return stellar.Stellar(K,data=d)
    def load(j,part,rep):
        assert j==model and setting==part
        folder=stellar.output(setting,'c' if j else 'none')
        files=list(dy.list_results(K,j,[folder]));file,info=files[rep]
        assert info['preset']==('c' if j else 'none')+'_none_main'
        with np.load(file) as r:
            return r['x'],r['meta'],dy.probability(r['lw']),info['logz']
    dy.Model=primary
    bp.distribution=load
    assert len(bp.experiments)==5
    bp.experiments.extend((j,k) for k,j in mapping)
    return setting,model
def check(mode,rep):
    i,j=activate(mode);h=dy.HOSTS[j]
    X,M,w,z=bp.distribution(j,i,rep)
    m=dy.Model(K);sel=np.argsort(w)[-16:]
    xx=X[sel];a,b=m.batch(xx,h);k=m.nw+7*j
    np.testing.assert_allclose(b,M[sel],atol=1.e-7)
    err=0.
    for x,r in zip(xx[:4],a):
        ref=m.chi(x[:k],x[k:],h)[2]
        err=max(err,abs(ref-r))
    assert err<2.e-5
    im0=bp.predict(m,xx,h,m.d['ti'])[:,:,:2].reshape(len(sel),20)
    for x,p in zip(xx,im0):
        np.testing.assert_allclose(p,m.predict(x[:k],h)[0][:20],atol=2.e-6)
    p=bp.model('base');rng=np.random.default_rng(32523+rep)
    ph=Photos(m,4454);mix=marginal(p,rng);rv=Pair(0.,22,None)
    for s in range(2):firststage(rng,m,p,mix,ph,rv,j,i,rep,s,1024,128)
    write('Achecks_%d_%d'%(mode,rep),[dict(mode=mode,rep=rep,setting=i,planet=j,
           nrv=m.nr,nj=m.nj,err=err,logz=z,ngaia=m.ng,nim=m.ni)])
    print('checked',mode,rep,m.nr,err,flush=True)
def main():
    action,kind=sys.argv[1:3]
    mode,rep,sat,it=map(int,sys.argv[3:7]);args=list(map(int,sys.argv[7:]))
    if action=='test':
        check(mode,rep)
        return
    activate(mode)
    group=(kind,mode,rep,sat,it)
    if action=='joint':
        bp.run(*group,*args);hist.analyses(hist.name(*group))
    elif action=='calib':cm.work(*group)
    elif action=='dynamics':dyn.batch(*group,*args)
    else:raise ValueError(action)
if __name__=='__main__':main()
