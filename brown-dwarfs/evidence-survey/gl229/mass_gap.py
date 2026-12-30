"""Fit a flexible discrepancy in the two mass estimates without an orbit.

This statistical control deliberately relaxes physical equality of the masses.
Mtot stays in the wide astrometric / A velocity orbit. Mpair=(1-d) Mtot
governs Ba/Bb. No third body contributes velocity, timing, acceleration,
photocentre reflex or image displacement. The q>0 test has exactly the same
mass-fraction prior as the interacting triple. The positive and negative
offsets in the signed controls are equally likely. None is a physical moon.

Samples use a separate proposal on d and a mixture of two sampling
distributions on the wide posterior. Undo both changes of measure before
comparison. Reuse the common-zero-point integration and dated photocentre
likelihood in common_error.py and history.py.
"""
import sys,os
import balanced as a
from balanced import bp,hist,cm,np,logsumexp
import phase_orbit
from scipy.special import erf
from scipy.integrate import quad
from pathlib import Path
R=bp.D/'mass_gap'
STORE=bp.D.parent/'outputs'/'gap'
low=.001
high=.10
def priors(q):
    q=np.asarray(q)
    x=abs(q); assert np.all(x<high+1.e-11)
    bright=x>=low
    logp=np.where(bright,1./(np.log(high/low)*np.maximum(x,low)),0.)
    pos=logp*(q>0.);neg=logp*(q<0.)
    proposal=.70*pos+.20*neg+.10*(~bright)/(2.*low)
    out={'positive':pos,'symmetric':.5*(pos+neg),'flexible':proposal}
    for sd in (.01,.03,.05):
        out['sigma%d'%round(100.*sd)]=np.exp(-.5*(x/sd)**2)/(np.sqrt(2.*np.pi)*sd*erf(high/(sd*np.sqrt(2.))))
    return out
def transform(t):
    u=np.asarray(t)
    assert np.all((u>=0.) & (u<1.))
    p=u<.7;n=(u>=.7)&(u<.9)
    y=np.empty_like(u,dtype=float)
    y[p]=low*(high/low)**(u[p]/.7)
    y[n]=-low*(high/low)**((u[n]-.7)/.2)
    y[u>=.90]=low*(2.*(u[u>=.90]-.90)/.1-1.)
    return y
def validate():
    n=200000
    u=(np.arange(n)+.5)/n
    q=transform(u)
    A=priors(q)
    np.testing.assert_equal(np.histogram(q,[-high,-low,low,high])[0],[40000,20000,140000])
    for key,L in A.items():
        def moment(x):return (1.+x**2)*np.exp(-.5*((x-.035)/.011)**2)
        numerical=quad(lambda x:float(priors(x)[key])*moment(x),-high,high,points=[-low,low],epsabs=1.e-11)[0]
        est=np.mean(L/A['flexible']*moment(q))
        np.testing.assert_allclose(np.mean(L/A['flexible']),1.,rtol=8.e-8)
        np.testing.assert_allclose(est,numerical,rtol=8.e-8)
        print('normalized',key,est,numerical)
def activate(mode,rep):
    # The unperturbed call does not change any of the wide observables.
    x,m,r,f,z,g=a.gt.recover(mode,rep)
    sample=.82*r+.18*f
    w=np.exp(-a.gt.tilt(m[:,5])-g)
    logcorr=-np.log(.82+.18/w)
    np.testing.assert_allclose(np.exp(logcorr)*sample,r,rtol=2.e-10)
    assert abs(sample.sum()-1.)<1.e-10
    def distribution(j,part,rep0):
        assert rep0==rep and mode==j and (part==0 if j else part is None)
        return x,m,sample,z
    bp.distribution=distribution
    original=bp.makefirst
    def stage(rng,model,p,mix,ph,rv,j,part,rep0,sat,n,b):
        assert sat==0
        selected={}
        def change(*args):
            X,sel,tot,plx,y,v,Z=original(*args)
            u=(np.arange(n)+rng.random())/n
            rng.shuffle(u)
            d=transform(u)
            selected['d']=d;selected['tot']=tot
            return X,sel,tot*(1.-d),plx,y,v,Z
        bp.makefirst=change
        try:
            outer,Z,eff=a.original_stage(rng,model,p,mix,ph,rv,j,part,rep0,0,n,b)
        finally:bp.makefirst=original
        assert Z==z
        o=outer;ix=o['ix'];sel=o['sel']
        np.testing.assert_allclose(o['mass'],selected['tot'][ix]*(1.-selected['d'][ix]),atol=1.e-10)
        o['total']=selected['tot'][ix]
        np.testing.assert_array_equal(o['total'],m[sel,5])
        o['stage']+=logcorr[sel]
        np.testing.assert_array_equal(o['vc'],o['wide'])
        assert not np.any(o['cb']) and not np.any(o['sat'])
        return o,Z,eff
    bp.firststage=stage
def summarize(name,mode,rep,it,verify=False):
    # Standalone rescoring also needs the precise two-line velocities
    # and the same exposure clock that built the stored samples.
    bp.exact()
    Y,Z=cm.group(None,name,mode,rep,0,it)
    np.testing.assert_array_equal(Y['cm'],Y['wide'])
    assert np.max(abs(Y['static']))<1.e-6
    x,v,g,sel=map(Y.get,('x','v','cm','sel'))
    q=1.-x[:,6]/Y['total']
    pr=priors(q)
    live=np.ones(7,bool)
    s=[cm.velocity(x,v,g,sd,live) for sd in (0.,300.)]
    den=np.logaddexp(*s);selfref=np.where(Y['origin'],s[1],s[0])
    # base is the proposal-specific reference integral. Reconstruct the
    # partition explicitly here. By contrast, gap_predict.py uses log,
    # which already includes Lref / (L0 + L300).
    np.testing.assert_allclose(Y['log'],Y['base']-den+selfref,atol=1.e-7,rtol=0.)
    np.testing.assert_allclose(np.logaddexp(Y['base']+s[0]-den,Y['base']+s[1]-den),Y['base'],rtol=0.,atol=2.e-9)
    h=cm.integrals(x,v,g,den,live,n=30)
    more=cm.integrals(x,v,g,den,live,n=24,step=(bp.tr<60370.).astype(float),scale=300.)
    vv={'shared0':s[0]-den,'shared300':s[1]-den,'step300':more[300][0]}
    vv.update({'half%d'%k:z[0] for k,z in h.items()})
    if verify:
        exact=cm.integrals(x,v,g,den,live,n=55)
        for k,z in h.items():
            test=abs(logsumexp(Y['base']+z[0])-logsumexp(Y['base']+exact[k][0]))
            assert test<.005
    rows=[]
    for v,delta in vv.items():
        base=Y['base']+delta
        np.testing.assert_allclose(base,Y['log']+(den-selfref)+delta,rtol=0.,atol=3.e-8)
        for prior,L in pr.items():
            use=L>0.
            weights=base[use]+np.log(L[use]/pr['flexible'][use])
            if not len(weights):continue
            ln=logsumexp(weights);w=np.exp(weights-ln);W=np.bincount(sel[use],weights=w)
            assert np.isfinite(w).all()
            row=dict(kind=name,mode=mode,rep=rep,it=it,variant=v,prior=prior,ln=ln,baseZ=Z,normalization=2,
               ess=1./(w@w),ess_wide=1./(W@W),maxw=w.max(),maxwide=W.max(),n=len(w),positive=w@(q[use]>0.))
            for key,val in [('frac',q),('missing',Y['total']-x[:,6]),('pair',x[:,6]),('total',Y['total'])]:
                for k,t in zip(['16','50','84'],bp.quant(val[use],w,[.16,.50,.84])):row[key+k]=t
            rows.append(row)
            if prior=='positive' and v=='half300':print('gap',row,flush=True)
    assert len(rows)==36
    bp.write(('test_' if verify else '')+'normgap_%s_%d_%d_%d'%(name,mode,rep,it),rows)
def main(keys,index,nrep,it,b,fac,action):
    assert bp.SUFFIX=='_all_bary'
    k,j=divmod(index,2);k,rep=divmod(k,nrep)
    name=keys.split(',')[k]
    if name not in bp.kinds:import balanced_colour
    check=action in ('test','retest')
    if check:validate()
    assert 0<=rep<=3 and action in ('run','test','finish','retest')
    R.mkdir(exist_ok=True)
    path=STORE/('check' if check else 'real')
    path.mkdir(exist_ok=True,parents=True)
    bp.saved=hist.saved=cm.saved=path
    phase_orbit.R=hist.R=bp.R=cm.R=path
    activate(j,rep)
    if action in ('run','test'):
        for t in a.chosen(name):
            bp.run(t,j,rep,0,it,b,fac)
            hist.analyses(hist.name(t,j,rep,0,it))
    phase_orbit.R=R
    summarize(name,j,rep,it,verify=check)
if __name__=='__main__':
    if sys.argv[1]=='normalization':validate()
    else:main(sys.argv[1],*map(int,sys.argv[2:7]),sys.argv[7])

