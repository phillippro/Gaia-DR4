"""Independent, locally sky-subtracted H-alpha photometry on a public MUSE subcube."""
from ground import *
from scipy.optimize import least_squares
from astropy.wcs import WCS

def cube():
    p=IN/'MUSE_58692.fits'
    with fits.open(p) as hd:
        H=hd[0].header;hdr=hd[1].header
        data=np.array(hd[1].data,dtype=float)
        var=np.array(hd['STAT'].data,dtype=float)
        assert H['PROG_ID']=='0103.D-0440(A)' and H['FLUXCAL']=='ABSOLUTE'
        assert hdr['BUNIT']=='10**(-20)*erg/s/cm**2/Angstrom' and hdr['CTYPE3']=='AWAV'
        assert hdr['CUNIT3']=='Angstrom'
        assert np.isclose(hdr['CD1_1']*3600.,-.2) and np.isclose(hdr['CD2_2']*3600.,.2)
        w=hdr['CRVAL3']+(np.arange(data.shape[0])+1.-hdr['CRPIX3'])*hdr['CD3_3']
        s=read('matches').query('sn_name==@HCC').iloc[0]
        x0,y0=WCS(hdr).celestial.all_world2pix(s.ra_sn,s.dec_sn,0)
        Y,X=np.indices(data.shape[1:])
        east,north=(x0-X)*.2,(Y-y0)*.2
        t=phase(.5*(H['MJD-OBS']+H['MJD-END']),HCC)
        return w,data,var,east,north,t
def weights(w,width=4500.,blue=(6490.,6550.),red=(6800.,6840.)):
    # Linear continuum removed per spaxel or after aperture summation.
    core=abs(w/(6562.8*(1+SN[HCC][1]))-1.)*299792.458<=width
    use=((w>=blue[0])&(w<=blue[1]))|((w>=red[0])&(w<=red[1]))
    assert not (use&core).any()
    D=np.column_stack([np.ones(len(w)),(w-6670.)/100.])
    coeff=np.gradient(w)*core
    coeff[use]-=coeff@D@np.linalg.pinv(D[use])
    return coeff
def spatial_fit(e,n,z):
    peak_at=np.unravel_index(np.nanargmax(z),z.shape)
    x0=e[peak_at];y0=n[peak_at]
    sel=((e-x0)**2+(n-y0)**2<2.8**2)&np.isfinite(z)
    x=e[sel];y=n[sel];data=z[sel]
    def res(p):
        a,b,f,ang,beta,zero,g1,g2=p
        r2=(x-a)**2+(y-b)**2
        return f*(1+r2/ang**2)**(-beta)+zero+g1*x+g2*y-data
    peak=np.max(data)
    q=least_squares(res,[x0,y0,peak,.7,2.5,np.median(data),0.,0.],
        bounds=([x0-.75,y0-.75,0.,.12,1.1,-np.inf,-np.inf,-np.inf],
                [x0+.75,y0+.75,np.inf,3.,12.,np.inf,np.inf,np.inf]),x_scale='jac',
        loss='soft_l1',f_scale=.02*peak,max_nfev=600)
    assert q.success and not np.any(q.active_mask[:2])
    a,b,f,ang,beta,zero,g1,g2=q.x
    return (a,b,2*ang*np.sqrt(2**(1/beta)-1),np.pi*f*ang**2/((beta-1)*.2**2),beta)

def main():
    w,data,var,e,n,t=cube()
    print('t, shape, valid',t,data.shape,np.isfinite(data).mean(),np.isfinite(var).mean())
    f14=1.e-6
    ww=weights(w)
    z=(ww@np.nan_to_num(data).reshape(len(w),-1)).reshape(data.shape[1:])*f14
    x,y,fwhm,moffat,beta=spatial_fit(e,n,z)
    print('Moffat x,y,FWHM,F14,beta',x,y,fwhm,moffat,beta)
    # The strongest compact broad-line and continuum features coincide within one spaxel.
    # Use the measured centroid. The nominal WCS is only a search center.
    psf=data[(w<6460)|(w>6960)].mean(0)
    idx=np.unravel_index(psf.argmax(),psf.shape)
    assert np.hypot(e[idx]-x,n[idx]-y)<.25 and np.hypot(x,y)<2.5
    wide=abs(w-6673)>28
    idx2=np.unravel_index((z*0.+np.sum(data[wide&(abs(w-6673)<85)],axis=0)).argmax(),z.shape)
    assert np.hypot(e[idx2]-x,n[idx2]-y)<.25
    gaia=result('rp_absolute').query('name==@HCC')
    v=gaia.loc[(gaia.t-t).abs().idxmin()]
    rows=[];out=[]
    for tag,u,p in [('catalog',0.,0.),('fitted',x,y)]:
        r=np.hypot(e-u,n-p)
        for inner,outer in [(2.3,2.8),(2.5,3.),(2.7,3.1)]:
            ann=(r>=inner)&(r<outer)
            assert np.sum(ann)*.2**2>0.92*np.pi*(outer**2-inner**2)
            for ap in [1.,1.25,1.5,1.75,2.,2.25]:
                core=r<ap
                W=core*1.-ann*core.sum()/ann.sum()
                assert np.all(np.isfinite(data[:,core|ann]))
                flux=np.einsum('ijk,jk->i',np.nan_to_num(data),W)
                err=np.sqrt(np.einsum('ijk,jk->i',np.nan_to_num(var),W*W))
                raw=ww@np.nansum(data[:,core],axis=1)
                f,s,ew,cont,mask=local(w,flux,err)
                assert np.isclose(f,ww@flux)
                f*=f14
                rows.append(dict(t=t,tG=v.t,gaia_F14=v.F14,gaia_s14=v.se14,tag=tag,dx=u,dy=p,fwhm=fwhm,beta=beta,
                     moffat_F14=moffat,aperture=ap,ann_in=inner,ann_out=outer,F14=f,se14=s*f14,raw14=raw*f14,ratio=v.F14/f,EW_A=ew,
                     L41=f*sphere(72.9)*1e-55*10**(.4*AH(HCC))))
                if tag=='fitted' and ap==2. and inner==2.5:
                    assert abs(w[flux.argmax()]-6562.8*(1+SN[HCC][1]))<5.
                    wave,gop,_=operator()
                    exc=(flux-cont)[mask]*np.gradient(w)[mask]
                    proj=np.array([np.interp(w[mask]/10*1.000276,wave,k) for k in gop.T])@exc/exc.sum()
                    with np.load(IN/'bases.npz') as basis:
                        X=np.array([basis['base'+str(k)] for k in (640,700,755,820,880,960,1040)]+[basis['0.0168_4.0_0']])
                    with np.load(IN/f'{SN[HCC][-1]}_response.npz') as hd:
                        k=np.where(hd['rp_tid']==int(v.tid))[0].item()
                        M=hd['rp_matrix'][k];b=hd['rp_mask'][k];ee=hd['rp_error'][k]
                        D=M[b]@X.T
                        A=np.column_stack([D[:,:-1],np.ones(len(D)),D[:,-1]])/ee[b,None]
                        recover=np.linalg.pinv(A)[-1]@(M[b]@proj/ee[b])
                    save([dict(t=t,tid=int(v.tid),F14=f,retention=recover,pred_RP=f*recover,
                               observed_RP=v.F14,sd_RP=v.se14,delta_in_RP_errors=(v.F14-f*recover)/v.se14,
                               peak_A=w[flux.argmax()],offset_arcsec=np.hypot(x,y))],'MUSE_injection')
                    for key,value in [('flux',flux),('error_diag',err),('continuum',cont)]:
                        assert np.isfinite(value).all()
                    save(dict(air_A=w,flux20=flux,error_diag20=err,continuum20=cont,mask=mask),'MUSE_spectrum')
                    for width in (3000,4000,4500,5000):
                        for b,a in [((6490.,6550.),(6800.,6840.)),((6420.,6500.),(6790.,6830.)),((6500.,6555.),(6950.,7010.))]:
                            f0=weights(w,width,b,a)@flux*f14
                            out.append(dict(width=width,blue=b[0],red=a[0],F14=f0,ratio=v.F14/f0))
    z=save(rows,'MUSE_apertures')
    print(z.query('ann_in==2.5')[['tag','aperture','F14','se14','raw14','ratio','EW_A']].round(5).to_string(index=False))
    print(save(out,'MUSE_sidebands').round(5).to_string(index=False))
if __name__=='__main__':main()
