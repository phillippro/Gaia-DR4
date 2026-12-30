"""Predict October spectra under a mass mismatch with no third-body motion.

Use deferred draws and the identical extraction, wavelength and calibration
settings as extra_velocity.py. No new fit to either October spectrum.
"""
from mass_gap import *
import extra_velocity as e
def acquire_gap(kind,mode,rep,sat,it,n,prior,validation):
    assert sat==0
    bp.exact()
    out=STORE/('check' if validation else 'real')
    bp.saved=hist.saved=cm.saved=out
    phase_orbit.R=hist.R=bp.R=cm.R=out
    fn=('test_' if validation else '')+'normgap_%s_%d_%d_%d.csv'%(kind,mode,rep,it)
    one,=[r for r in bp.read(R/fn) if r['variant']=='half300' and r['prior']==prior]
    d,Z=cm.group(None,kind,mode,rep,0,it)
    x=d['x'];v=d['v'];g=d['cm'];live=np.ones(7,bool)
    np.testing.assert_array_equal(g,d['wide'])
    q=1.-x[:,6]/d['total']
    pdf=priors(q)
    den=np.where(d['origin'],cm.velocity(x,v,g,300.,live),cm.velocity(x,v,g,0.,live))
    change=cm.integrals(x,v,g,den,live,n=30)[300][0]
    use=pdf[prior]>0.
    val=d['log'][use]+change[use]+np.log(pdf[prior][use]/pdf['flexible'][use])
    L=logsumexp(val)
    assert one['normalization']=='2'
    assert abs(L-float(one['ln']))<1.e-7 and abs(float(one['baseZ'])-Z)<1.e-7,(prior,L,one['ln'],Z,one['baseZ'])
    rng=np.random.default_rng(978241+1000*rep+100*mode+it)
    take=np.where(use)[0][bp.dy.resamp(np.exp(val-L),n,rng)]
    idx,back=np.unique(take,return_inverse=True)
    snapshot={k:y[idx] for k,y in d.items()}
    X,M=a.gt.recover(mode,rep)[:2]
    np.testing.assert_allclose(M[snapshot['sel'],5],snapshot['total'])
    assert not np.any(snapshot['sat'])
    return snapshot,X[snapshot['sel']],back.ravel(),one
def run(keys,index,nrep,it,n):
    k,j=divmod(index,2);k,rep=divmod(k,nrep)
    name=keys.split(',')[k];test=it==14
    predictions=[];scores=[]
    for prior in ['positive','sigma3']:
        e.acquire=lambda *args:acquire_gap(*args,prior,test)
        meta,notes,draw,parents=e.simulate(name,j,rep,0,it,n)
        assert max(abs(draw[:,3]))<.05
        predictions.append(dict(notes,prior=prior))
        for i in (48,51,57):
            for data in e.line_stats(i):
                scores+=e.evaluate(draw,parents,dict(meta,prior=prior),data)
    assert len(scores)==120
    prefix='test_' if test else ''
    q='%s_%d_%d_%d'%(name,j,rep,it)
    phase_orbit.R=R
    bp.write(prefix+'forecast_'+q,predictions)
    bp.write(prefix+'scores_'+q,scores)
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))

