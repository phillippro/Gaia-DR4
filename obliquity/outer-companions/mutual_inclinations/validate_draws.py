"""Check each fit against its original samples and direct Kepler solver."""
from common import *
from smc import Orbit,model_inputs
def main():
    k=0;worst=0.;max_mismatch=0.
    for j,(h,r,s,o,_,_) in enumerate(model_inputs()):
        if not r['was_primary']:continue
        m=Orbit(s,o);alt=Orbit(s,o,.25)
        for label,n,steps in [('fit',1024,8),('deep',2048,14),('refined',4096,24)]:
            for t in [0,1]:
                p=R/'draws'/(h.replace(' ','_')+'_'+label+'_'+str(t)+'.npz')
                with np.load(p) as f:
                    assert int(f['seed'])==592027+j*100+t+n
                    assert int(f['steps'])==steps and str(f['source_id'])==r['source_id']
                    assert np.allclose(m.conf,f['conf'],rtol=1.e-9,atol=1.e-9)
                    x=f['unit'][::91]
                    assert np.allclose(m.convert(x),f['chain'][::91])
                    dev=max(np.max(abs(f['loglike'][::91]-m(x))),np.max(abs(f['otherlike'][::91]-alt(x))))
                    max_mismatch=max(max_mismatch,dev)
                    if label=='refined':
                        worst=max(worst,m.check(x[:10]),alt.check(x[:10]))
                    k+=1
    print('Reevaluated primary and shared-noise likelihoods in',k,'particle files.')
    print('Largest saved log-likelihood difference',max_mismatch)
    print('Largest log-likelihood difference from an independent Kepler solver on selected final draws',worst)
    assert k==96 and worst<1.e-5 and max_mismatch<1.e-7
if __name__=='__main__':main()
