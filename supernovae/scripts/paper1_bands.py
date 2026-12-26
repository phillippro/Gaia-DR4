"""Flux density in six broad wavelength intervals, independent of the Planck law."""
import numpy as np
import pandas as pd
from scipy.linalg import block_diag,solve_triangular
from scipy.stats import chi2
from paper1_inputs import CACHE, ROOT
from paper1_response import RESPONSE

BINS=CACHE/'bin_response.npz'
EDGES=np.array([300,420,500,600,700,850,1200])


def build():
    import gaiaxpy
    wave=np.arange(300.,1201.)
    k=np.searchsorted(EDGES[1:-1],wave,side='right')
    y=1e-19*np.eye(len(EDGES)-1)[:,k]
    m,_=gaiaxpy.simulate(pd.DataFrame(dict(source_id=np.arange(1,len(y)+1),flux=list(y))),
                         wave,save_file=False,disable_info=True)
    np.savez(BINS,bp=np.stack(m.bp_coefficients),rp=np.stack(m.rp_coefficients),
             version=gaiaxpy.__version__,edges=EDGES)


def run(out=ROOT/'output'):
    from paper1_xp import projected_host, base_ids, EARLY, POST, CONTROL
    from paper1_models import physical_grid
    with np.load(RESPONSE) as r,np.load(BINS) as basis:
        basis=physical_grid(basis)
        assert np.array_equal(EDGES,basis['edges']) and r['version']==basis['version']
        ids=base_ids(r)
        rows,matrices=[],{}
        for name,tid in [('early',EARLY),('post',POST),('control',CONTROL)]:
            bands=[projected_host(r,b,ids,tid) for b in ['bp','rp']]
            C=block_diag(*[a[2] for a in bands])
            A=np.vstack([band[1]@basis[b].T for b,band in zip(('bp','rp'),bands)])
            d=np.concatenate([a[0].difference.to_numpy() for a in bands])
            L=np.linalg.cholesky(C)
            D=solve_triangular(L,A,lower=True)
            z=solve_triangular(L,d,lower=True)
            f,_,rank,_=np.linalg.lstsq(D,z,rcond=None)
            assert rank==len(f)
            cov=np.linalg.inv(D.T@D)
            val=np.sum((z-D@f)**2)
            dof=len(d)-len(f)
            print(name,val,dof,chi2.sf(val,dof),np.linalg.cond(D),flush=True)
            matrices[name]=cov*1e-38
            for lo,hi,u,e in zip(EDGES[:-1],EDGES[1:],f,np.sqrt(cov.diagonal())):
                rows.append(dict(epoch=name,transit_id=tid,lo_nm=lo,hi_nm=hi,F_lambda_W_m2_nm=u*1e-19,
                                 sigma_W_m2_nm=e*1e-19,snr=u/e,chi2=val,dof=dof))
    pd.DataFrame(rows).to_csv(out/'xp_bins.csv',index=False)
    np.savez(out/'xp_bin_covariance.npz',**matrices)


if __name__=='__main__':
    if not BINS.exists():
        build()
    run()
