"""Numerical determinant and scalar/batch identity for each chart."""
from sample import *
for k in IDS:
    m=Model(k)
    c=None;row=[]
    for h in HOSTS:
        p=Posterior(m,h,chart=c);c=p.chart
        err=p.verify(n=32)
        yy=p.batch(np.random.default_rng(98743).random((512,p.dim)))
        row.append((h,round(err,9),int(np.isfinite(yy).sum())))
    print(k,row,flush=True)

