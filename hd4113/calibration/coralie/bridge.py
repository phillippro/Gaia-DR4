"""Same-data control for Gaia's sensitivity to b, with every nuisance parameter refitted.
The reference and control differ only in the template in the Gaia abscissae.
"""
import argparse,json
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from dataset import assemble,OUTPUT
from sampling import FITS,initialize
from sensitivity import unthinned
from check_fit import predict

def ratio(diff0,diff1):
    # Equal mixture bridge with expectations normalized separately for each set.
    def eq(c):return expit(diff0-c).mean()-expit(c-diff1).mean()
    c=brentq(eq,-300.,300.,xtol=1.e-9)
    return float(c)
def test():
    # Exact synthetic normalizer check by deterministic integration.
    from scipy.special import ndtri
    z=ndtri((np.arange(80000)+.5)/80000)
    for shift,s in [(1.6,0.),(.55,4.),(3.,-8.)]:
        a=shift*z-.5*shift**2+s;b=a+shift**2
        assert abs(ratio(a,b)-s)<1.e-8
    rng=np.random.default_rng(4113)
    ref=assemble('extended')
    p=initialize(ref,rng,24,1)
    with np.load(FITS/'joint'/'param_draws.npz') as f:p[:,:15]=f['p'][:,2,:15]
    from model import Model
    full=ref(p)
    ans={}
    for name in ['joint_gaia0','joint_gate4_gaia0','joint_fixed60_gaia0','joint']:
        m=assemble('extended',name)
        assert m.gaia_reflex==(1. if name=='joint' else 0.)
        lp,a=m(p,True)
        assert np.isfinite(lp).all()
        if name=='joint':
            np.testing.assert_allclose(lp,full,rtol=0.,atol=1.e-7)
        errs=[]
        for x,y in zip(p[:2],a[:2]):
            scores,off,beta,cov=predict(m,x)
            np.testing.assert_allclose(y[6:9],scores,atol=2.e-5,rtol=1.e-8)
            errs.append(abs(y[6:9]-scores))
        ans[name]=np.max(errs,axis=0).tolist()
    print('independent residual/determinant checks',ans,flush=True)
    (OUTPUT/'control_gls.json').write_text(json.dumps(ans,indent=2)+'\n')
def run(case='extended',alt='extended_gaia0',stride=20):
    info=[json.loads((FITS/c/'config.json').read_text()) for c in [case,alt]]
    assert info[0]['matrix']==info[1]['matrix'] and info[0]['source']==info[1]['source']
    p1,y1=unthinned(case,stride)
    p0,y0=unthinned(alt,stride)
    def calc(d,p,y,other,scale):
        m=assemble(d['source'],d['case'],**d.get('options',{}))
        assert m.gaia_reflex==scale and m.meta['matrix_sha256']==d['matrix']
        assert m.meta['options'].get('gaia_reflex',1.)==scale
        np.testing.assert_allclose(m(p[:,7]),y[:,7],atol=1.e-7,rtol=0)
        return m(other.reshape(-1,p.shape[-1])).reshape(other.shape[:2]),m.meta['options']
    a,ref=calc(info[0],p1,y1,p0,1.)
    b,control=calc(info[1],p0,y0,p1,0.)
    assert ref=={k:v for k,v in control.items() if k!='gaia_reflex'}
    # log f_full/f_control evaluated at each control (0) and full (1) draw.
    d0=a-y0;d1=y1-b
    v=ratio(d0,d1)
    overlap=float(expit(d0-v).mean()+expit(v-d1).mean())
    blocks=[ratio(d0[i:i+6],d1[i:i+6]) for i in range(0,24,6)]
    remove=[ratio(d0[np.arange(24)//6!=i],d1[np.arange(24)//6!=i]) for i in range(4)]
    jack=float(np.std(remove,ddof=0)*np.sqrt(3.))
    levels=[.025,.16,.5,.84,.975]
    result=dict(case=case,control=alt,log_ratio=v,ratio=np.exp(v),n_full=y1.size,n_control=y0.size,
         overlap=overlap,groups=blocks,delete_one=remove,jackknife_log_se=jack,
         dlog_from_control=np.quantile(d0,levels).tolist(),dlog_from_full=np.quantile(d1,levels).tolist())
    print(result,flush=True)
    (OUTPUT/(case+'_bridge.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    np.savez_compressed(OUTPUT/(case+'_bridge.npz'),logratio_control=d0,logratio_reference=d1)
    assert overlap>.01 and np.ptp(blocks)<.6 and jack<.12,'Need more overlap or intermediate ensembles'
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--case',default='extended');cli.add_argument('--alt',default='extended_gaia0')
    cli.add_argument('--stride',type=int,default=20);cli.add_argument('--test',action='store_true')
    a=cli.parse_args()
    if a.test:test()
    else:run(a.case,a.alt,a.stride)
