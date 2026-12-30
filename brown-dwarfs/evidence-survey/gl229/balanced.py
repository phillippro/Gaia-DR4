"""Link a balanced Gl 229 wide-orbit proposal with the original observations.

The reference no-circumbinary experiment draws from the tilted posterior,
then removes the artificial sampling factor and its normalization *inside*
the integral. For the hypothesis with a circumbinary body we draw directly
from the restored distribution, since the total mass can greatly exceed the
binary mass. Either route uses the same physically unmodified base evidence.
The trial option validates all proposal and likelihood identities.
"""
import bridge_pair as bp, history as hist, common_error as cm, gl_tilt as gt
from splits import selection,Test
from bridge_pair import np,sys,logsumexp
import os
add=selection('common')
assert not set(add)&set(bp.kinds)
bp.kinds.extend(add)
base_model=bp.model
def model(kind):
    if kind not in add:return base_model(kind)
    return bp.prep(Test(kind))
bp.model=model
def chosen(kind):
    alt='shared' if kind=='base' else kind+'_shared'
    assert kind in bp.kinds and alt in bp.kinds
    return kind,alt
def configure(mode,rep,sat):
    assert mode in (0,1) and sat in (0,1) and 0<=rep<4
    x,m,w,f,z,g=gt.recover(mode,rep)
    def selection_data(j,part,r):
        assert rep==r and j==mode and (part is None if mode==0 else part==0)
        return x,m,f if not sat else w,z
    bp.distribution=selection_data
    def corrected_stage(*args):
        res,base,e=original_stage(*args)
        assert args[9]==sat and base==z
        if not sat:
            scale=-gt.tilt(res['total'])-g
            np.testing.assert_allclose(np.exp(scale)*f[res['sel']],w[res['sel']],rtol=1.e-9)
            res['stage']+=scale
        return res,base,e
    bp.firststage=corrected_stage
original_stage=bp.firststage
def check(kind,mode,rep,sat,n=96):
    configure(mode,rep,sat)
    rows=[]
    for label in chosen(kind):
        p=model(label);q=bp.marginal(p,np.random.default_rng(95003))
        assert p.shared==300.*label.endswith('shared') and getattr(p,'retain',None) is None
        for i,v in enumerate((p.init,q.center)):
            direct=bp.direct(p,v,bp.observed(p,v,bp.PLX,v[6],None,np.zeros(7)))
            err=direct-p.function(v)
            np.testing.assert_allclose(err,0.,atol=1.e-7,rtol=1.e-10)
            rows.append(dict(mode=mode,rep=rep,sat=sat,kind=label,step=i,d=p.dim,eff=1./(q.w@q.w),
                             prop_error=q.verify(),lnZ=q.norm,err=err))
    # Run the full pipeline for a tiny batch with a distinct run number.
    # Do not release test draws to the production summary path.
    folder=bp.D.parent/'outputs'/'balanced_check'
    folder.mkdir(parents=True,exist_ok=True)
    bp.saved=hist.saved=cm.saved=folder
    # The write function and readpair lookup use phase_orbit.R and history.R.
    import phase_orbit
    phase_orbit.R=hist.R=cm.R=bp.R=folder
    trial=71
    for label in chosen(kind):
        bp.run(label,mode,rep,sat,trial,n,4)
        hist.analyses(hist.name(label,mode,rep,sat,trial))
    cm.work(kind,mode,rep,sat,trial)
    phase_orbit.R=bp.D/('phases'+bp.SUFFIX)
    bp.write('balanced_check_%s_%d_%d_%d'%(kind,mode,rep,sat),rows)
    print('checked',rows,flush=True)
def main(keys,index,nrep,it,b,factor,action):
    assert bp.SUFFIX=='_all_bary'
    i,sat=divmod(index,2);i,mode=divmod(i,2);k,rep=divmod(i,nrep)
    name=keys.split(',')[k]
    if action=='test':return check(name,mode,rep,sat,b)
    assert 4<=it<20 and action in ('run','finish')
    configure(mode,rep,sat)
    for key in chosen(name):
        tag=hist.name(key,mode,rep,sat,it)
        if action=='run':
            bp.run(key,mode,rep,sat,it,b,factor)
            hist.analyses(tag)
        else:
            for stem in ['','hist_']:
                assert (bp.saved/(stem+tag+'.npz')).exists()
    cm.work(name,mode,rep,sat,it)
if __name__=='__main__':
    main(sys.argv[1],*map(int,sys.argv[2:7]),sys.argv[7])
