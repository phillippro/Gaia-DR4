"""Rebuild missing optional JSON sidecars from completed HD 4113 NPZ dumps.
A custom chart has no automatic centre chi-square. Nine first attempts
reached the final JSON serializer with a NaN in that optional field. Verify
the native samples before rebuilding and leave missing metadata null.
"""
from known4113 import *
import ast,hashlib
def run():
    m=Model(K);rows=[]
    for i in range(9):
        d=O/'planet4113'
        log=D/'logs'/('bd_4113_52001515_%d.out'%i)
        info=ast.literal_eval(next(x for x in log.read_text().splitlines() if x.startswith("{'hd':")).replace("'center_chi2': nan","'center_chi2': None"))
        assert info['job']=='52001515' and info['seed']==887640+i and info['center_chi2'] is None
        h=info['host'];j=info['model'];file=d/('4113_M%d_%d.npz'%(j,info['seed']))
        with np.load(file) as f:a=dict(f)
        z=a['logz'][-1];err=a['logzerr'][-1]
        assert np.isfinite(z) and np.isfinite(err) and abs(z-logsumexp(a['logwt']))<1.e-8
        assert np.all(np.diff(a['logz'])>=-1.e-7)
        logw=a['logwt']-z
        ok=np.isfinite(logw)&(logw>-70.)
        np.testing.assert_allclose(a['lw'],logw[ok],atol=1.e-7)
        c=Planet(m,h,info['scale'],info['preset'],a['chart'])
        assert c.verify()<1.e-5
        ll,x=c.batch(a['u'],True)
        np.testing.assert_allclose(ll,a['logl'][ok],rtol=1.e-8,atol=1.e-6)
        np.testing.assert_allclose(x,a['x'],rtol=1.e-10,atol=1.e-9)
        _,meta=m.batch(x,h)
        np.testing.assert_allclose(meta,a['meta'],rtol=1.e-10,atol=1.e-7,equal_nan=True)
        p=file.with_suffix('.json')
        info.update(logz=float(z),err=float(err),ncall=int(a['ncall'].sum()),niter=len(logw)-info['nlive'],
         ess=float(1./np.exp(2.*logw).sum()),H=None,elapsed_s=None,logmax=float(ll.max()),finite=len(x),
         source_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),reverified_from='52001515')
        if not p.is_file():sample.jsonsave(p,info)
        assert json.loads(p.read_text())==info
        rows.append(dict(**info,error_logl=max(abs(ll-a['logl'][ok])),normalization=float(logsumexp(a['lw']))))
        print(i,h,z,err,rows[-1]['error_logl'],flush=True)
    write('planet4113_restored',rows)
    summary()
if __name__=='__main__':run()
