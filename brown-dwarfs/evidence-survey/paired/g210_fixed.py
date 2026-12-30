"""Direct constraints at fixed physical masses and alternative calibrations."""
from target_regions import *
import target_regions as base
# Each region type has the same log P and log fraction priors, renormalized
# over the stated support. Quantities are fractions of the *total* on B.
new={
    'fourfive':(100.,300.,4./75.,5./75.),
    'halftwo':(100.,300.,1.5/75.,2.5/75.),
    'threefive':(100.,300.,3./75.,5./75.),
    'below':(100.,300.,.03,.05),
    'centre':(100.,300.,.05,.08),
    'latest':(208.,300.,.05,.10)
}
REGIONS.update(new)
def check(cases):
    rng=np.random.default_rng(231209)
    rows=[]
    for case in cases.split(','):
        for j in (2,3):
            a=Extended(case,j)
            for region in list(new)+['large','last','tail']:
                b=Target(case+'_'+region,j)
                mx=0.
                for z in rng.uniform(.04,.96,(8,b.dim)):
                    f,p,m=b.get(z);g,v,u=a.get(b.restore(z))
                    assert min(f,g)>-1.e80
                    assert b.l<m[51]<b.h and b.a<p[21]<b.b
                    np.testing.assert_allclose(p,v,rtol=1.e-12,atol=1.e-11)
                    mx=max(mx,abs(f-g))
                assert mx<1.e-5
                rows.append(dict(case=case,region=region,j=j,k=b.extra,n=8,diff=mx))
    write(S/'expanded.csv',rows);print(len(rows),max(t['diff'] for t in rows))
if __name__=='__main__':
    if sys.argv[1]=='check':check(sys.argv[2])
    else:
        x=sys.argv[2].split(',');i=int(sys.argv[1])
        r,k=divmod(i,len(x));c,g=x[k].split(':')
        if g in ['fourfive','halftwo','threefive']:assert 'heavy' in c.split('-')
        for j in (2,3):
            run(c,g,j,r,int(sys.argv[3]),int(sys.argv[4]))

