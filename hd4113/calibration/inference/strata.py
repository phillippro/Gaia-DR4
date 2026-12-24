"""Within-transit scatter, by gate. Uses robust median residuals only for a diagnostic."""
from epoch import *
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

def main():
    c=CCD()
    with np.load(OUTPUT/'main_tails.npz') as f:r=np.median(f['r'][::10],axis=0)
    rows=c.rows()
    g=rows[:,4].astype(int);gate=c.gate[c.good]
    assert len(gate)==len(r)
    print('Mixed gate transits',[int(t) for t in np.unique(g) if np.ptp(gate[g==t])],flush=True)
    data={}
    for label,sel in [('all',gate>0),('4',gate==4),('other',gate!=4)]+[(str(h),gate==h) for h in (7,8,9)]:
        t=g[sel];y=r[sel];s=rows[sel,3]
        u=np.unique(t);B=(t[None,:]==u[:,None])
        n=len(y)-len(u)
        def assess(j):
            v=s**2+j**2
            m=(B@(y/v))/(B@(1/v))
            q=np.sum((y-m@B)**2/v)
            det=np.sum(np.log(v))+np.sum(np.log(B@(1/v)))
            return q,q+det
        mle=minimize_scalar(lambda j:assess(j)[1],bounds=(0.,.8),method='bounded')
        data[label]=dict(n=len(y),dof=n,n_transit=len(u),sigma_med=float(np.median(s)),nominal=assess(0.)[0],
            jitter=mle.x,jitter_chi2=assess(mle.x)[0],nominal_sf=chi2.sf(assess(0.)[0],n))
        print(label,data[label],flush=True)
    (OUTPUT/'gates.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
