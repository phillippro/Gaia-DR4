"""Checksummed TESS Sector 91 pixels at 2-minute cadence. Bin by 12 min."""
from us_k2 import *
url='https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/tess2025099153000-s0091-0000000049040340-0288-s_tp.fits'
sector='https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=242.6330864&dec=-19.2184707'
def reduce(root):
    name=url.split('/')[-1];p=root/name
    if not p.is_file():subprocess.run(['curl','-fLsS','--retry','2',url,'-o',str(p)],check=True)
    with fits.open(p)as h:
        assert all(rawcheck(p,q)for q in h[:3])and h[3].header['NAXIS2']==0
        d=h[1].data
        lc=read(root/next(r['name']for r in rd(K/'space.csv')if r['name'].startswith('tess')))
        l=d['CADENCENO']
        assert np.array_equal(l,lc['CADENCENO'])
        y=d['FLUX'].astype(float);sd=d['FLUX_ERR'].astype(float)
        use=(d['QUALITY']==0)&(lc['QUALITY']==0)&np.isfinite(d['TIME'])&np.isfinite(y+sd).all((1,2))
        M=(h[2].data&2)>0
        delta=np.linalg.solve(WCS(h[2].header).pixel_scale_matrix,np.array([5340.,-2340.])/3.6e6)
        assert (M==((lc['ap']&2)>0)).all()
        loss=np.abs(y[:,M].sum(1)-lc['SAP_FLUX'])
        assert np.nanpercentile(loss[use],99.9)<.01
        g=d['CADENCENO'][use]//6;v,n=np.unique(g,return_counts=True);sel=n>=4
        first=np.r_[0,np.cumsum(n)[:-1]]
        def av(y):
            return (np.add.reduceat(y[use],first,axis=0)/n.reshape([-1]+[1]*(np.ndim(y)-1)))[sel]
        summary=dict(file=name,url=url,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size,verified=3,
             n=len(d),good=use.sum(),combined=sel.sum(),dE=delta[0],dN=delta[1],dist=np.linalg.norm(delta),nc=M.sum(),
             error=np.nanmax(loss[use]),ref=h[1].header['BJDREFI'],sector_url=sector)
        data=dict(t=av(d['TIME'].astype(float)),cad=v[sel],n=n[sel],y=av(y).astype('f4'),
            sd=np.sqrt(av(sd**2)/n[sel,None,None]).astype('f4'),pos=av(np.c_[d['POS_CORR1'],d['POS_CORR2']]),
            m=M,a=np.array([h[2].header['CRPIX1'],h[2].header['CRPIX2']])-1.,delta=delta,
            sap=av(lc['SAP_FLUX']),pdc=av(lc['PDCSAP_FLUX']))
    print(summary)
    save(K/'tess.csv',[summary])
    np.savez_compressed(K/'tess.npz',**data)
if __name__=='__main__':reduce(Path(sys.argv[1]))
