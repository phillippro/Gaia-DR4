"""Test excess sky motion on B using same-epoch absolute A and B minus A.
See HOST_SUM.md for the measurement equation and assumptions. The program
makes no network calls and computes no time conversions or orbit priors.
"""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import chi2,f
from pathlib import Path
from itertools import combinations
import argparse,csv,json,sys
COORD=['A_E','A_N','rel_E','rel_N']
def read(path):
    with Path(path).open(newline='',encoding='utf-8-sig') as q:
        return list(csv.DictReader(q))
def cols(rows,names):
    try:v=np.array([[float(r[k]) for k in names] for r in rows])
    except (KeyError,TypeError,ValueError) as err:
        raise ValueError('Missing or invalid column in '+', '.join(names)) from err
    if not np.isfinite(v).all():raise ValueError('All entries must be finite')
    return v
def covariance(C,n):
    if C.shape!=(4*n,4*n) or not np.isfinite(C).all():
        raise ValueError('Expected a finite 4N by 4N raw measurement covariance')
    if not np.allclose(C,C.T,rtol=1.e-10,atol=1.e-10):raise ValueError('Asymmetric covariance')
    C=(C+C.T)*.5
    eig=np.linalg.eigvalsh(C)
    if eig.min()<-1.e-11*eig.max():raise ValueError('Indefinite covariance')
    U=np.kron(np.eye(n),np.column_stack([np.eye(2),np.eye(2)]))
    V=U@C@U.T
    np.linalg.cholesky(V)
    return V
def solve(rows,cov=None,omit=0,controls=None,allow_lag=False,season=False):
    """Return the largest p among the prespecified deletions and all fits.
    Positions and 1-sigma errors in microarcseconds, covariance in their
    squares. Optional controls are (independent residual degrees of freedom,
    sum of their squared residuals in the assumed noise units).
    """
    n=len(rows)
    if n<4 or omit not in (0,1,2) or n-omit<4:
        raise ValueError('Retain at least four visits and omit zero, one or two')
    t,tR=cols(rows,['A_bjd','rel_bjd']).T
    lag=max(abs(t-tR))
    if lag>1.e-9 and not allow_lag:
        raise ValueError('Time mismatch. Supply simultaneous epochs or use --allow-lag to run a timing diagnostic')
    if np.ptp(t)==0:raise ValueError('At least two distinct dates required')
    if controls is not None:
        dof,ss=controls
        if not (dof>0 and ss>0 and np.isfinite([dof,ss]).all()):
            raise ValueError('Controls require positive degrees of freedom and sum of squares')
    static=any(k in rows[0] for k in ('wide_E','wide_N'))
    r=cols(rows,COORD)
    y=r[:,:2]+r[:,2:]
    if static:y-=cols(rows,['wide_E','wide_N'])
    par=cols(rows,['pf_E','pf_N'])
    if cov is None:
        s=cols(rows,['s_'+k for k in COORD]).ravel()
        if np.any(s<=0):raise ValueError('Require positive independent errors')
        cov=np.diag(s*s)
    V=covariance(np.asarray(cov,dtype=float),n)
    results=[]
    for excluded in combinations(range(n),omit):
        ids=np.array([j for j in range(n) if j not in excluded])
        xx=np.ravel(np.column_stack([2*ids,2*ids+1]))
        L=np.linalg.cholesky(V[np.ix_(xx,xx)])
        dt=(t[ids]-t[ids].mean())/365.25
        x=[np.ones(len(ids)),dt,dt*dt]
        if season:
            groups=np.array([rows[j]['season'] for j in ids])
            x.extend(groups==s for s in sorted(set(groups))[1:])
        H=np.column_stack([np.kron(np.column_stack(x),np.eye(2)),par[ids].ravel()])
        v=solve_triangular(L,np.column_stack([H,y[ids].ravel()]),lower=True)
        h,b=v[:,:-1],v[:,-1]
        a,_,rank,_=np.linalg.lstsq(h,b,rcond=None)
        df=len(b)-rank
        if rank!=h.shape[1] or df<1:
            raise ValueError('Frame fit is singular or has no residual degrees of freedom')
        res=b-h@a
        chi=float(res@res)
        if controls is None:stat=chi;tail=chi2.sf(stat,df)
        else:
            stat=(chi/df)/(ss/dof);tail=f.sf(stat,df,dof)
        results.append(dict(omitted_rows=[j+1 for j in excluded],degrees=int(df),
                        chi2=chi,statistic=stat,p=float(tail)))
    return dict(test='F' if controls else 'chi-square',visits=n,exclude_count=omit,
                maximum_lag_days=float(lag),same_epoch=bool(lag<=1.e-9),wide_subtracted=static,
                interpretation='Excess motion in the combined track' if lag<=1.e-9 else
                        'Timing diagnostic only. Motion of A can enter the sum.',
                maximum_p=max(r['p'] for r in results),subsets=results)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',help='CSV of positions and times')
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--independent',action='store_true',help='Use independent errors in s_A_E through s_rel_N')
    g.add_argument('--covariance',help='CSV of the raw 4N by 4N covariance, row order given in HOST_SUM.md')
    p.add_argument('--omit',type=int,choices=[0,1,2],default=0,help='Protect against this many anomalous dates')
    p.add_argument('--controls',type=float,nargs=2,metavar=('DF','SUMSQ'),help='Estimate the common scale from independent controls')
    p.add_argument('--allow-lag',action='store_true',help='Diagnostic only when A and B minus A have different times')
    p.add_argument('--season',action='store_true',help='Fit one position offset per season')
    a=p.parse_args()
    try:
        cov=None if a.independent else np.loadtxt(a.covariance,delimiter=',')
        result=solve(read(a.data),cov,a.omit,a.controls,a.allow_lag,a.season)
        out=json.dumps(result,indent=2,allow_nan=False)
    except (KeyError,OSError,ValueError,np.linalg.LinAlgError) as exc:p.error(str(exc))
    print(out)
if __name__=='__main__':main()
