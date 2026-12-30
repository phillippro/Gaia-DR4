"""Independent peak estimator in the pipeline's rectified J1520 products.
Same integrations as the individual FLTs. Keep out of the imaging likelihood.
"""
from imaging import *
rows=[]
for f in sorted((P/'drizzle').glob('ib0v42*drz.fits')):
    with fits.open(f) as z:
        h=z[0].header
        a=z['SCI'].data.astype(float);w=WCS(z['SCI'].header,z)
        ref=apparent('j1520',h['EXPSTART'])
        wpos=w.all_world2pix([ref],0)[0]
        y,x=np.indices(a.shape);d=np.hypot(x-wpos[0],y-wpos[1])
        assert 0.<wpos[0]<a.shape[1] and 0.<wpos[1]<a.shape[0]
        # Smooth to ensure positive curvature in sub-pixel fits.
        r=ndi.gaussian_filter(np.nan_to_num(a),.79)
        d[d>20.]=np.inf
        def center(mask):
            j,i=np.unravel_index(np.argmax(np.where(mask,r,-np.inf)),r.shape)
            u,v=np.meshgrid(np.arange(-1,2),np.arange(-1,2))
            B=r[j-1:j+2,i-1:i+2]
            assert B.min()>0
            m=np.stack([np.ones_like(u),u,v,u*u,v*v,u*v],axis=2)
            _,X,Y,A,C,M=np.linalg.lstsq(m.reshape(-1,6),np.log(B).ravel(),rcond=None)[0]
            assert A<0 and 4*A*C>M*M
            return np.array([i,j])+np.linalg.solve([[2*A,M],[M,2*C]],[-X,-Y])
        p=center(d<6.5);q=center((np.hypot(x-p[0],y-p[1])>5)&(d<20.))
        v=orient(w,[p,q]);pa=np.rad2deg(np.arctan2(*v))%360
        rows.append(dict(file=f.name,band=h['FILTER'],sha256=hashlib.sha256(f.read_bytes()).hexdigest(),east=v[0],north=v[1],
                         sep=np.linalg.norm(v),pa=pa,url='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/'+f.name))
        print(f.name,np.round([*p,*q,*v,np.linalg.norm(v),pa],2))
assert len(rows)==4
save(P/'drizzle_check.csv',rows)
