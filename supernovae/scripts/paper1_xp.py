"""Forward fit XP detector samples, retaining one-sided temperature constraints."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.linalg import block_diag, solve_triangular
from scipy.stats import chi2
import paper1_models as models
import paper1_response as response
from paper1_inputs import CACHE, ROOT, XP, SID, sha

EARLY=30470500153837139
POST=33718580176752800
CONTROL=28481475042481476
OUT=ROOT/'output'


def base_ids(r):
    # Reject whole visits with anomalous total counts in either arm before fitting a template.
    good=[]
    for band in ['bp','rp']:
        k=band+'_'
        ix=(r[k+'time'] < 57067) & (r[k+'use'].sum(1)>=50)
        sums=np.where(r[k+'use'],r[k+'flux'],0).sum(1)[ix]
        med=np.median(sums)
        mad=1.4826*np.median(np.abs(sums-med))
        good.append(set(r[k+'id'][ix][abs(sums-med)<5*mad]))
    return sorted(good[0]&good[1])


def projected_host(r,band,ids,tid,rcond=.06):
    k=band+'_'
    M,F,E,U,I=[r[k+key] for key in ('matrix','flux','err','use','id')]
    isbase=np.isin(I,ids)
    n=int(isbase.sum())
    if n<5:
        raise ValueError('Insufficient two-arm pre-event observations')
    target,=np.flatnonzero(I==tid)
    use=U[target]
    mat=M[target][use]
    flux=F[target,use]
    err=E[target,use]
    # Map a shared latent host spectrum into every transit's own sample system.
    # Truncated SVD suppresses the null directions of the inverse problem.
    def solve(ix):
        ok=ix[:,None]&U
        X=M[ok]/E[ok,None]
        y=F[ok]/E[ok]
        return np.linalg.lstsq(X,y,rcond=rcond)[0]
    beta=solve(isbase)
    template=mat@beta
    jack=np.array([mat@solve(isbase&(I!=i)) for i in I[isbase]])
    jackcov=np.cov(jack.T)*(n-1)**2/n
    # Account for coherent aperture/background changes with the robust dispersion
    # of the pre-event mean residual. Retain photon noise separately.
    offsets=np.array([np.mean(F[j,U[j]]-M[j,U[j]]@beta) for j in np.flatnonzero(isbase)])
    scatter=1.4826*np.median(abs(offsets-np.median(offsets)))
    C=np.diag(err**2)+jackcov+scatter**2*np.ones_like(jackcov)
    rows=pd.DataFrame(dict(transit_id=tid,band=band,sample=np.where(use)[0],
                      pwl=r[k+'pwl'][target,use],observed=flux,sigma=err,
                      template=template,difference=flux-template,sky_sigma=scatter))
    return rows,mat,C


def profile(data,curves,cov,temps):
    L=np.linalg.cholesky(cov)
    y=solve_triangular(L,data,lower=True)
    x=solve_triangular(L,curves.T,lower=True).T
    w=(x*x).sum(1)
    a=np.maximum(0,(x@y)/w)
    chi=np.sum((y[None,:]-a[:,None]*x)**2,axis=1)
    j=chi.argmin()
    delta=chi-chi[j]
    dof=len(y)-2
    result=dict(n=len(y),dof=dof,chi2=chi[j],p=chi2.sf(chi[j],dof),
                T_grid_best=temps[j],T_at_edge=bool(j==0 or j==len(temps)-1),
                F550=a[j]*1e-19,delta_null=y@y-chi[j])
    for cut,label in [(1.,68),(3.84146,95)]:
        ok=delta<=cut
        half=np.sqrt((cut-delta[ok])/w[ok])
        result[f'T_lo{label}']=np.nan if ok[0] else temps[ok][0]
        result[f'T_hi{label}']=np.nan if ok[-1] else temps[ok][-1]
        result[f'F550_lo{label}']=max(0,(a[ok]-half).min())*1e-19
        result[f'F550_hi{label}']=(a[ok]+half).max()*1e-19
    return result,delta,a,curves[j]*a[j]


def fit(r,grid,out):
    ids=base_ids(r)
    print('Accepted host visits',ids,flush=True)
    temps=np.geomspace(grid['temp'][0],grid['temp'][-1],1601)
    summaries,profiles,samples,continua=[],[],[],[]
    for label,tid in [('early',EARLY),('post',POST),('control',CONTROL)]:
        for rc in ([.06,.02,.15] if tid==EARLY else [.06]):
            bands=[projected_host(r,b,ids,tid,rc) for b in ['bp','rp']]
            df=pd.concat([a[0] for a in bands],ignore_index=True)
            C=block_diag(*[a[2] for a in bands])
            for ie,ebv in enumerate(grid['ebvs']):
                if ie>0 and (tid!=EARLY or rc!=.06):
                    continue
                xp=[]
                for b,(_,M,_) in zip(('bp','rp'),bands):
                    raw=grid[b][ie]@M.T
                    xp.append(CubicSpline(np.log(grid['temp']),raw,axis=0)(np.log(temps)))
                curves=np.hstack(xp)
                fitrow,d,a,pred=profile(df.difference.to_numpy(),curves,C,temps)
                fitrow.update(epoch=label,transit_id=tid,ebv=ebv,svd_cut=rc,n_host=len(ids),
                              cal_mode='PhotPipe_DR4_forward',version=str(grid['version']))
                summaries.append(fitrow)
                if rc==.06 and ie==0:
                    profiles.append(pd.DataFrame(dict(epoch=label,T=temps,delta=d,F550=a*1e-19)))
                    samples.append(df.assign(epoch=label,model=pred,err_total=np.sqrt(C.diagonal())))
                    if tid!=CONTROL:
                        wl=np.arange(336.,1021.,2.)
                        continuum=models.model(wl,fitrow['T_grid_best'],ebv)*fitrow['F550']/1e-19
                        continua.append(pd.DataFrame(dict(epoch=label,wavelength_nm=wl,
                                              model_Flambda_W_m2_nm=continuum)))
    out.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(summaries).to_csv(out/'xp_fits.csv',index=False)
    for name,tables in [('xp_profile',profiles),('xp_pixels',samples),('xp_continuum',continua)]:
        pd.concat(tables).to_csv(out/f'{name}.csv',index=False)
    print(pd.DataFrame(summaries)[['epoch','ebv','svd_cut','n','chi2','p','T_grid_best','T_lo68','T_hi68','F550']])


def run(library,out=OUT):
    import gaiaxpy
    if not library.is_file():
        raise FileNotFoundError(library)
    if not models.GRID.exists() or str(np.load(models.GRID)['version'])!=gaiaxpy.__version__:
        models.build()
    if not response.RESPONSE.exists():
        response.build(library)
    with np.load(response.RESPONSE) as resp:
        refresh=(str(resp['library'])!=sha(library) or str(resp['version'])!=gaiaxpy.__version__
                 or str(resp['input'])!=sha(XP/f"{SID['ASASSN-15lh']}.xml"))
    if refresh:
        response.build(library)
    with np.load(response.RESPONSE) as r,np.load(models.GRID) as grid:
        fit(dict(r),models.physical_grid(grid),out)


def main():
    p=ArgumentParser()
    p.add_argument('--photpipe-lib',type=Path,default=CACHE/'calibrations.h5')
    p.add_argument('--output-dir',type=Path,default=OUT)
    a=p.parse_args()
    run(a.photpipe_lib,a.output_dir)


if __name__=='__main__':
    main()
