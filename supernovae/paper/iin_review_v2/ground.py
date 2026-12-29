"""Aperture and flux-scale comparison using the eight released ESO spectra.
Programs 199.D-0143(H), 1103.D-0328(B). Preserve the native measurements.
"""
from measure import *
from astropy.io import fits
from line_response import operator
from hashlib import sha256

def local(w,y,err,blue=(6490,6550),red=(6800,6840),width=4500):
    center=6562.8*(1+SN[HCC][1]) # wavelengths in air
    cont=(((w>=blue[0])&(w<=blue[1]))|((w>=red[0])&(w<=red[1])))
    assert np.all(np.isfinite(y[cont]))
    X=np.column_stack([np.ones(len(w)),(w-center)/100.])
    core=abs(w-center)<=width/299792.458*center
    assert w[core].min()>blue[1] and w[core].max()<red[0]
    # Linear continuum in observed wavelength. Use channel widths and propagate
    # variances through the actual linear estimator, including its sidebands.
    weights=np.gradient(w)*core.astype(float)
    pinv=np.linalg.pinv(X[cont]);base=pinv@y[cont];continuum=X@base
    weights[cont]-=(weights@X)@pinv
    assert np.max(abs(weights@X))<1e-6
    flux=weights@y
    return flux,np.linalg.norm(weights*err),flux/base[0]/(1+SN[HCC][1]),continuum,core
def synthetic(w,y,band):
    a,q,_,_=filt(band)
    assert w[0]<a[0] and w[-1]>a[-1]
    # Integrate at native spectral sampling to retain the line peak.
    f=q/np.gradient(a);f[[0,-1]]*=2.
    wgt=np.interp(w,a,f,left=0,right=0)*np.gradient(w)
    return (wgt@y)/(wgt@(c*1e10*1e-26/w**2))
def main():
    eso=read('eso_products')
    gaia=result('rp_absolute').query('name==@HCC').sort_values('t')
    vgroup=np.cumsum(np.r_[False,np.diff(gaia.t)>1.])
    visits=gaia.groupby(vgroup).median(numeric_only=True)
    rows=[];info=[];modelcheck=[]
    for path in sorted(IN.glob('NTT_*.fits')):
        gr=int(path.stem[-2:]);band='r' if gr==11 else 'i'
        with fits.open(path,checksum=True) as spec:
            hdr=spec[0].header;d=spec[1].data[0]
            assert hdr['OBJECT']==HCC and hdr['FLUXCAL']=='ABSOLUTE'
            mjd=hdr['MJD-OBS']
            w,y,e=[np.array(d[k],dtype=float) for k in ['WAVE','FLUX','ERR']]
            assert np.all(np.diff(w)>0)
            assert np.isfinite(w+y+e).all()
        ref=eso[(abs(eso.t_min-mjd)<1e-5)&(eso.instrument_name=='EFOSC')].iloc[0]
        dp=ref.obs_publisher_did.split('?')[1]
        info.append(dict(file=path.name,product=dp,programme=hdr['PROG_ID'],mjd=mjd,
                    url='https://dataportal.eso.org/dataPortal/file/'+dp,sha256=sha256(path.read_bytes()).hexdigest()))
        t=phase(mjd,HCC);index=(visits.t-t).abs().idxmin();v=visits.loc[index]
        # Include signed fluxes. Put both calibrations on file and report the temporal gap.
        ph,W,le,ri=interp(HCC,band,[t]);synth=synthetic(w,y,band)
        norm=(W@ph.f).item()/synth
        alt=np.exp((W@np.log(ph.f)).item())/synth
        err=np.linalg.norm(W*ph.e.to_numpy())/synth
        f,ef,ew,continuum,core=local(w,y,e)
        variants=[local(w,y,e,width=x)[0] for x in [3000,4000,5000]]
        variants+=[local(w,y,e,blue=bb,red=rr)[0] for bb,rr in [((6420,6500),(6790,6830)),((6500,6555),(6950,7010))]]
        lum=sphere(72.9)*10**(.4*AH(HCC))*1e-41
        row=dict(file=path.name,grism=gr,t=t,tG=v.t,dt=t-v.t,tL=le[0],tR=ri[0],band=band,
                  raw_F14=f*1e14,raw_e14=ef*1e14,FLUXERR=hdr['FLUXERR'],syn_mJy=synth,
                  scale=norm,scale_e=err,scale_log=alt,F14=norm*f*1e14,EW_rest=ew,
                  min14=min(variants)*norm*1e14,max14=max(variants)*norm*1e14,
                  L41=norm*f*lum,gaia_F14=v.F14,gaia_L41=v.L41,ntrans=np.sum(vgroup==index),
                  ratio_raw=v.F14/(f*1e14),ratio_scaled=v.F14/(f*norm*1e14))
        rows.append(row)
        # Project just the continuum-subtracted feature. This does not simulate
        # a full host or an absolute calibration. Flux-conserving native channel sums.
        wave,op,_=operator()
        centers=(w[core]/10.)*1.000276
        excess=(y-continuum)[core]*np.gradient(w)[core]
        assert np.isclose(excess.sum(),f,atol=1.e-22)
        proj=np.array([np.interp(centers,wave,k) for k in op.T])@excess/f
        with np.load(IN/'bases.npz') as bases:
            basis=np.array([bases['base'+str(k)] for k in (640,700,755,820,880,960,1040)]+[bases['0.0168_4.0_0']])
        with np.load(IN/f'{SN[HCC][-1]}_response.npz') as r:
            for tid,M,b,ee in zip(*(r['rp_'+s] for s in ['tid','matrix','mask','error'])):
                if tid not in set(gaia.loc[vgroup==index,'tid']):continue
                X=M[b]@basis.T
                A=np.column_stack([X[:,:-1],np.ones(len(X)),X[:,-1]])/ee[b,None]
                scale=np.linalg.pinv(A)[-1]@(M[b]@proj/ee[b])
                modelcheck.append(dict(file=path.name,t=t,tid=tid,retention=scale))
    assert len(rows)==8
    save(info,'ESO_sources');d=save(rows,'ground_hcc');save(modelcheck,'line_injection')
    print(d[['grism','t','tG','tL','tR','raw_F14','scale','F14','EW_rest','gaia_F14','ratio_scaled']].round(3).to_string(index=False))
    print(result('line_injection').groupby('file').retention.median())
if __name__=='__main__':main()
