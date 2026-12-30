"""Independent two-minute aperture and image checks for J1316 A.

Reproject the calibrated field to the target-pixel stamp. The shared
detector geometry and exposure times are checked against the original
SPOC products, without combining these data as independent light curves.
"""
from ffi_extract import *
from ffi_pack import combine
from us_k2 import rawcheck
from astropy.io import fits
from astropy.wcs import WCS
import subprocess,hashlib
TP=OUT/'tp'
def prepare(path,info):
    sec=int(info['sector']);key=info['key']
    name=info['name'].replace('-s_lc','-s_tp')
    url=info['url'].replace('-s_lc.','-s_tp.')
    f=path/name
    if not f.exists():
        z=f.with_suffix('.part')
        subprocess.run(['curl','-fL','-sS','--max-time','440','--retry','1','-o',str(z),url],check=True)
        assert z.stat().st_size>3.e6
        z.rename(f)
    tag=f'{key}_{sec}'
    with fits.open(f)as h:
        assert [u.name for u in h][:3]==['PRIMARY','PIXELS','APERTURE']
        if len(h)>3:
            assert h[3].name=='TARGET COSMIC RAY'
            print('CR table',len(h[3].data),h[3].data.names,flush=True)
        for a in h[:3]:
            assert 'CHECKSUM'in a.header
            assert (a.verify_checksum() if 'DATASUM'in a.header else rawcheck(f,a))==1
        b=h[0].header;g=h[1].header;r=h[1].data
        assert b['TICID']==int(info['tic'])and b['SECTOR']==sec
        assert g['BJDREFI']==2457000 and g['TIMESYS']=='TDB'
        with fits.open(D/'field'/'other'/info['name'])as lc:
            m=lc[1].data
            assert np.allclose(r['TIME'],m['TIME'],equal_nan=True)
            raw=m['SAP_FLUX'].astype(float);pd=m['PDCSAP_FLUX'].astype(float)
            mag=m['PDCSAP_FLUX_ERR'].astype(float)
        ori=np.array([g['1CRV5P'],g['2CRV5P']])
        dt=g['TIMEDEL'];assert abs(dt*86400.-120.)<1.e-5
        keep=(r['QUALITY']==0)&np.isfinite(r['TIME'])&np.isfinite(pd+raw+mag)
        allpix=np.isfinite(r['FLUX']+r['FLUX_ERR'])&(r['FLUX_ERR']>0.)
        keep&=allpix.all(axis=(1,2))
        print(tag,len(keep),sum(keep),flush=True)
        assert sum(keep)>5000
        t=r['TIME'][keep].astype(float);y=r['FLUX'][keep].reshape(len(t),-1).astype(float)
        e=r['FLUX_ERR'][keep].reshape(len(t),-1).astype(float)
        aperture=(h[2].data.ravel()&2)>0
        # No crowding correction is applied to simple aperture photometry.
        p0=y[:,aperture].sum(1)
        check=np.max(abs(p0-raw[keep]))
        assert check<.02,check
        pos=np.c_[r['POS_CORR1'],r['POS_CORR2']][keep].astype(float)
        lc0=np.c_[raw[keep],pd[keep],mag[keep]]
        w=WCS(h[2].header)
        header_grid=w.all_world2pix([[199.140143,57.60899576],[199.14115816,57.59705535]],0) if key=='w33' else None
    with np.load(OUT/f'{tag}.npz')as c:
        xy=c['xy'];ori0=c['orig']
    with np.load(WORK/f'scene_{tag}.npz')as c:
        loc=c['pos']+ori0-ori;z=c['shape'];F=c['flux'];C=int(c['cidx']);live=c['stars'].tolist()
    assert np.max(abs(loc[:2]-xy[:2]-ori0+ori))<1.e-8
    mapoff=np.max(abs(loc[:2]-header_grid))if header_grid is not None else 0.
    # Official TP and FFI headers can refer to different reference
    # attitudes. Require differential agreement on the A-B vector
    # and check absolute agreement after the independently fitted
    # sector translation, without moving either source alone.
    mapped=relative=0.
    if header_grid is not None:
        diff=loc[:2]-header_grid
        mapped=np.max(abs(diff+z[:2]))
        relative=np.max(abs(diff[0]-diff[1]))
        print('header, translated, baseline',mapoff,mapped,relative,flush=True)
        assert mapoff<.25 and mapped<.08 and relative<.01
    with np.load(OUT/f'{key}_response.npz')as r:
        p=spline_filter(r[str(sec)],order=3)
    M=np.median(y,axis=0);err=np.median(e,axis=0)
    d=y-M;h=.002
    K=lambda zz:response(p,loc,zz)
    profile=K(z)
    der=np.column_stack([((K(z+v)-K(z-v))@F)/(2.*h)for v in np.eye(5)*h])
    live=[j for j in live if profile[:,j].sum()>.085]
    assert live[:3]==[0,1,C]
    H=np.column_stack([profile[:,live],SKY,der])
    R,sv,test=projector(H,err)
    x=d@R.T
    res=d-x@H.T
    diag=np.c_[x[:,-8:-3],np.sqrt(np.mean((res/err)**2,1))]
    cnt=len(live)
    s=R[:3]@(err[:,None]**2*R[:3].T)
    v=x[:,:3]
    mix=np.c_[v,v[:,0]+v[:,2],lc0,pos,diag]
    dp=R[:3]@profile[:,[0,1,C]]
    assert np.max(abs(dp-np.eye(3)))<1.e-6
    b0=profile[:,[0,1,C]][aperture].sum(0)
    data=dict(t=t,dt=dt,f=mix,coef=R[:3],H=H,sigma=err,origin=ori,pos=loc,z=z,flux=F,C=C,cov=s,ap=aperture,
              nlive=cnt,profile=profile,idx=np.flatnonzero(keep))
    TP.mkdir(exist_ok=True)
    np.savez_compressed(TP/f'flux_{tag}.npz',**data)
    # Retain only the unbinned images for the pre-reported event
    # intervals. These are useful for difference images after fitting.
    if key=='w33' and sec in (15,22):
        a=rd(OUT/'dv_ephemeris.csv')[0]
        centre=float(a['TEPOCH'])+float(a['TPERIOD'])*(0 if sec==15 else 3)
        ok=abs(t-centre)<.62
        np.savez_compressed(TP/f'pixels_{tag}.npz',t=t[ok],y=y[ok].astype('f'),e=e[ok].astype('f'),M=M,ref=centre)
    m=dict(key=key,sector=sec,tic=info['tic'],name=name,url=url,n=len(keep),kept=sum(keep),
            sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size,
            x0=ori[0],y0=ori[1],wcs_diff=mapoff,wcs_fit=mapped,wcs_pair=relative,aperture=sum(aperture),ap_A=b0[0],ap_B=b0[1],ap_C=b0[2],
            nlive=cnt,rank=sv,test=test,check_e_s=check,
            median_A=np.median(lc0[:,1]),scatter_A=mad(v[:,0]),scatter_B=mad(v[:,1]),
            scatter_H=mad(v[:,0]+v[:,2]),attitude=np.median(diag[:,-1]))
    print(m,flush=True)
    return m
if __name__=='__main__':
    key=sys.argv[2];sr=list(map(int,sys.argv[3:]))
    rows=[prepare(Path(sys.argv[1]),r) for r in rd(OUT/'archive_data.csv')if r['key']==key and r['source']=='SPOC'and int(r['sector'])in sr]
    assert len(rows)==len(sr)
    save(OUT/f'pixels_{key}_{"-".join(map(str,sr))}.csv',rows)
