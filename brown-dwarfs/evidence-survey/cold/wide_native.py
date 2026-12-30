"""Expanded 25x25 detector controls around the J1316 TESS field.

Align overlapping FFI pixels at the *detector* level. Extract the same
A/B/C/D brightness changes while varying the background model and the
flux of the very faint neighbour next to B. Outside the original stamp
mask bright stars using the sector median. Preserve instrument-only
projections that annihilate all four stellar response columns.
"""
from ffi_extract import *
from ffi_pack import ephemeris,timing
from dip_external import trial
from astropy.io import fits
import hashlib,io,subprocess
from zipfile import ZipFile
from scipy.ndimage import median_filter
from scipy.linalg import eigh
W=OUT/'wide'
VY,VX=np.indices((25,25)).reshape(2,-1)
def picture(p,pos,z):
    dx,dy,wx,wy,sh=z
    x,y=pos.T
    rx=VX[None]-x[:,None]-dx
    ry=VY[None]-y[:,None]-dy
    A=np.array([[1.-wx,-sh],[-sh,1.-wy]])
    h=map_coordinates(p,[58.+9.*(A[1,1]*ry+A[1,0]*rx),58.+9.*(A[0,0]*rx+A[0,1]*ry)],order=3,mode='constant',prefilter=False)
    return h.T*np.linalg.det(A)
def frame(tmp,s):
    ref=next(r for r in rd(OUT/'w33_downloads.csv')if r['sector']==str(s))
    url=ref['url'].replace('y=11&x=11','y=25&x=25')
    p=tmp/f'ffi_w33_25_{s}.zip'
    if not p.exists():
        stub=p.with_suffix('.part')
        subprocess.run(['curl','-fL','-sS','--max-time','525','--retry','1','-o',str(stub),url],check=True)
        stub.rename(p)
    with ZipFile(p)as z:
        name,=[n for n in z.namelist()if n.endswith('.fits')]
        data=z.read(name)
    with np.load(OUT/f'w33_{s}.npz')as small,fits.open(io.BytesIO(data))as h:
        assert len(h)==3 and all(x.verify_checksum()==1 for x in h)
        H=h[1].header;d=h[1].data
        assert int(H['SECTOR'])==s and int(H['CAMERA'])==int(ref['camera'])and int(H['CCD'])==int(ref['ccd'])
        assert H['TIMESYS']=='TDB'and H['BJDREFI']==2457000
        shift=small['orig']-np.array([H['1CRV5P'],H['2CRV5P']])
        assert np.max(abs(shift-7.))<1.e-6
        ii=small['index']
        assert np.all(d['CADENCENO'][ii]==small['cadence'])
        assert np.all(d['QUALITY'][ii]==0)
        clock=np.max(abs(d['TIME'][ii]-small['time']))*86400.
        Y=d['FLUX'][ii].astype('f4');E=d['FLUX_ERR'][ii].astype('f4')
        assert Y.shape==(len(ii),25,25)and E.shape==Y.shape
        err=np.max(abs(Y[:,7:18,7:18]-small['y']))
        ee=np.max(abs(E[:,7:18,7:18]-small['e']))
        assert clock<.02 and err==0. and ee==0.
        name0=dict(sector=s,camera=ref['camera'],ccd=ref['ccd'],size=25,name=name,url=url,
                   bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),cadences=len(ii),clock=clock,flux_check=err,error_check=ee)
    return Y.reshape(len(ii),-1),E.reshape(len(ii),-1),name0
def scene(s):
    tag='w33_'+str(s)
    cat=[r for r in rd(OUT/'w33_source_map.csv')if int(r['sector'])==s and r['role']!='A2'and max(abs(float(r[k])-5.)for k in ('x','y'))<7.7]
    with np.load(WORK/f'scene_{tag}.npz')as z:
        pos=z['pos']+7.;stars=z['stars'];shape=z['shape'];C=int(z['cidx']);flux=z['flux']
    assert len(cat)==len(pos)
    D=next(j for j,r in enumerate(cat)if r['source_id']=='1566378769035512064')
    near=next(j for j,r in enumerate(cat)if r['source_id']=='1566378730381121664')
    assert all(i in stars for i in (0,1,C,D))
    use=list(dict.fromkeys([0,1,C,D]+list(stars)))
    # Keep the faint neighbour for a separate diagnostic even if not
    # bright enough to enter the main scene on its own.
    extra=int(near not in use)
    if extra:use.append(near)
    with np.load(OUT/'w33_response.npz')as z:p=spline_filter(z[str(s)],order=3)
    fn=lambda z:picture(p,pos,z)
    H=fn(shape)
    h=.002
    deriv=np.column_stack([(fn(shape+u)-fn(shape-u))@flux/(2.*h)for u in np.eye(5)*h])
    with np.load(WORK/f'flux_{tag}_full.npz')as z:
        R=z['w'];Y=z['y'];keep=z['keep'];M=z['H'];sd=z['s'];vars0=z['p']
        core=(abs(VX-12)<=5)&(abs(VY-12)<=5)
        assert np.max(abs(H[core][:,stars]-M[:,:len(stars)]))<1.e-6
        assert np.max(abs(deriv[core]-M[:,-5:]))<1.e-5
    return H[:,use],deriv,pos[use],np.array([cat[j]['source_id']for j in use]),flux[use],extra,use.index(near),core,sd,M,R,Y,keep,vars0
def reduce(tmp,s,eph,untrimmed=None,full_matrix=False):
    Y,E,d=frame(tmp,s)
    H,J,xy,ids,flux,extra,near,core,sd0,M,R0,base,ok,vs=scene(s)
    t,dt,z=timing('w33',s,eph);t=t[:,1]
    # Require exactly the full-frame cadences used for the detector maps.
    with np.load(OUT/f'native/data_FFI_{s}.npz')as f:
        b=f['t'];reference=f['base'];quiet=f['quiet']
    i=np.searchsorted(t,b-1.e-9);assert max(abs(t[i]-b))<1.e-7 and ok[i].all()
    if untrimmed is None:
        t=t[i];Y=Y[i];E=E[i];vs=vs[i];base=base[i]
    else:
        original=np.zeros(len(t),bool);original[i]=True
        quiet=np.ones(len(t),bool)
        for p,e,w0,r in trial().values():quiet&=abs((t-e+p/2.)%p-p/2.)>.32
        assert np.sum(quiet)>.75*len(t)
    x=(VX-12.)/12.;y=(VY-12.)/12.;w=np.c_[x,y]
    plane=np.c_[np.ones(len(x)),x,y]
    quad=np.c_[plane,x*x,x*y,y*y]
    # Exclude any bright outer pixels and steep gradients that cannot be
    # safely modeled without a larger catalogue. Preserve the central data.
    finite=np.isfinite(Y+E).all(0)&(E>0.).all(0)
    assert finite[core].all()
    F=np.nanmedian(Y,axis=0).astype(float)
    err=np.nanmedian(E,axis=0).astype(float)
    F[~finite]=np.nanmedian(F);err[~finite]=np.nanmedian(err)
    Y[:,~finite]=F[~finite];Y=Y.astype(float)-F
    check=np.max(np.ptp(Y[:,core]@R0.T-base,axis=0))
    assert check<1.e-4
    delta=(Y[:,core]if untrimmed is None else Y[i][:,core])@R0[1]-reference[:,1]
    assert np.ptp(delta)<1.e-4
    clipped=F-np.median(F[finite])
    clean=(clipped<max(3.*mad(F[finite]),1.2))&(clipped>-4.*mad(F[finite]))
    clean&=median_filter(clipped.reshape(25,25),3).ravel()<max(1.8*mad(F[finite]),1.2)
    use=finite&(clean|core)
    assert sum(use)>255
    # Add the old detector noise floor and a conservative outer floor.
    sig=np.maximum(err,mad(np.diff(Y,axis=0))/np.sqrt(2.))
    sig[core]=sd0
    sig=np.maximum(sig,.025)
    ref=H[:,:-1]if extra else H
    main=np.c_[ref,J]
    px=np.eye(25)[VX];py=np.eye(25)[VY]
    far=use&(~core)
    safe=np.array([k for k in range(25)if min(sum((VX==k)&use),sum((VY==k)&use))>=4])
    # Remove constant, x, y slope directions from column / row effects.
    def contrasts(P,T):
        Q=np.linalg.qr(T,mode='reduced')[0]
        A=P[:,safe];A=A-Q@(Q.T@A)
        u,v,_=np.linalg.svd(A[use],full_matrices=False)
        return A@_.T[:,v>1.e-5]
    row=contrasts(py,quad);col=contrasts(px,quad)
    special=np.c_[row,col]
    schemes={'small':(main,plane,core),'wide':(main,plane,use),'curve':(main,quad,use),
             'row':(main,np.c_[quad,row],use),'column':(main,np.c_[quad,col],use),
             'both':(main,np.c_[quad,special],use),
             'near':(np.c_[H,J],np.c_[quad,special],use)}
    vectors=[];checkrows=[];weights=[];control=[];data=[]
    for lab,(h,sky,keep)in schemes.items():
        D=np.c_[h,sky]
        P,sv,eps=projector(D[keep],sig[keep])
        Z=np.zeros((len(P),625));Z[:,keep]=P
        hit=Z@H;L=Y@Z.T
        if lab=='small':assert np.ptp(L[:,1]-base[:,1])<1.e-5
        assert np.max(abs(hit[:4,:4]-np.eye(4)))<1.e-6
        sd=np.sqrt((Z**2)@(sig**2))
        lc=np.c_[L[:,:4],L[:,near]if lab=='near'else L[:,0]+L[:,2]]
        data.append(lc);weights.append(Z[:4])
        checkrows.append(dict(sector=s,model=lab,used=sum(keep),nstar=h.shape[1]-5,cols=Z.shape[0],rank=sv,error=eps,
                             noise_B=sd[1],B_scale=mad(lc[quiet,1]),B_near=hit[1,near],near_B=hit[near,1],
                             D_scale=mad(lc[quiet,3]),A_scale=mad(lc[quiet,0]),B_diff=mad(np.diff(lc[:,1]))/np.sqrt(2.)))
        # The instrument-only coefficients remove all catalogue templates.
        if lab=='near':
            Wsky=Z[H.shape[1]:]
            assert np.max(abs(Wsky@H))<1.e-5
            control.append(Y@Wsky.T)
            skyweight=Wsky
    # Alternative background monitors learned only from outer pixels,
    # after removing every known stellar response exactly.
    Z=Z[:len(H.T)]
    residual=Y[:,far]-(Y@Z.T)@H[far].T
    test=H[far]-(H.T@Z.T@H[far].T).T
    assert abs(test).max()<1.e-6
    X=residual/sig[far]
    X=X-X[quiet].mean(0)
    N=X[quiet].T@X[quiet]
    val,A=eigh(N,subset_by_index=[N.shape[0]-12,N.shape[0]-1])
    control.append(X@A[:,::-1])
    # Save native trajectories and small exposure cutouts. Retain only
    # the time channels needed on the cluster. The images can be read
    # again given the verified download record.
    zone=np.zeros(len(t),bool)
    for label,(p,e,w0,r)in trial().items():
        zone|=abs((t-e+p/2.)%p-p/2.)<.74
    d.update(n=len(t),core=int(core.sum()),blank=int(far.sum()),sky=int(skyweight.shape[0]),near=ids[near],baseline=check,
             max_leakage=np.max(abs(skyweight@H)),outside=np.max(abs(test)),near_nominal=flux[near])
    header=dict(t=t,dt=dt,quiet=quiet,models=list(schemes),data=np.stack(data,1).astype('f4'),
                z=np.column_stack(control).astype('f4'),nx=12)
    if untrimmed is not None:
        return untrimmed(s,d,header,original,vs,checkrows,weights,skyweight,Z,Y,E,finite,use,far,H,ids,F,sig,near,*([D]if full_matrix else []))
    np.savez_compressed(W/f'astro_{s}.npz',**header)
    np.savez_compressed(W/f'map_{s}.npz',H=H,J=J,pos=xy,ids=ids,flux=flux,near=near,core=core,mask=use,sd=sig,
                        Y=Y[zone].astype('f4'),zone=zone,F=F,weights=np.array(weights),sky=skyweight)
    save(W/f'status_{s}.csv',[d])
    save(W/f'test_{s}.csv',checkrows)
    print(s,d['n'],sum(zone),sum(use),d['max_leakage'],d['near_nominal'],np.round([r['B_scale']for r in checkrows],2),flush=True)
if __name__=='__main__':
    W.mkdir(exist_ok=True)
    eph=ephemeris()
    for s in map(int,sys.argv[2:]):reduce(Path(sys.argv[1]),s,eph)

