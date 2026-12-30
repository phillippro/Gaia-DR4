"""What does a fading source 90 arcsec from J1316 A do to the B channel?

Reconstruct the same full detector matrix as the extended TESS search.
Add a free component at the location of the edge star M and reproject
all channels, including detector terms. Store linear transfer responses
also for small PSF, position and width errors on M alone.
"""
from wide_native import *
from ffi_pack import C
R=OUT/'reopen';DEST=OUT/'edge'
SID='1566378356718650880'
def release(s,meta,h,original,parameters,checks,weights,SK,Z,Y,E,finite,use,far,H,ids,F,sig,near,D):
    old=rd(R/f'status_{s}.csv')[0]
    with np.load(R/f'use_{s}.npz') as v:
        assert np.max(abs(v['t']-h['t']))<1.e-7
        xerr=np.max(abs(v['X'][:,:11]-h['z'][:,:11]))
        yerr=np.max(abs(v['Y'][:,:5]-h['data'][:,-1]))
    assert xerr<1.e-5 and yerr<1.e-5,(xerr,yerr)
    assert SID not in ids
    cat=[r for r in rd(OUT/'w33_source_map.csv')if int(r['sector'])==s and r['role']!='A2'and max(abs(float(r[k])-5.)for k in ('x','y'))<7.7]
    j=next(i for i,r in enumerate(cat)if r['source_id']==SID)
    with np.load(WORK/f'scene_w33_{s}.npz')as z:
        pos=z['pos']+7.;shape=z['shape'];flux=z['flux'];proxy=z['original']
    assert len(cat)==len(pos)
    with np.load(OUT/'w33_response.npz')as z:p=spline_filter(z[str(s)],order=3)
    info=cat[j]
    ra,dec=np.deg2rad([float(info[k])for k in ('ra','dec')])
    with np.load(OUT/f'w33_{s}.npz')as raw:time=raw['time']-raw['correction']
    x=EPH[s](time)
    unit=np.array([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)])
    sec=(time-h['t'])*86400.+x@unit/C
    assert max(abs(sec))<.35
    profiles=np.vstack([shape,shape+np.eye(5)*[.10,.10,.06,.06,.05],shape-np.eye(5)*[.10,.10,.06,.06,.05],np.zeros(5)])
    V=np.column_stack([picture(p,pos[j:j+1],v)for v in profiles])
    Q=np.vstack([Z,SK])
    assert np.max(abs(Q@D-np.eye(len(Q))))<1.e-5
    A=np.c_[D,V[:,0]]
    G,sv,c=projector(A[use],sig[use])
    P=np.zeros((len(G),625));P[:,use]=G
    trans=Q@V;fitted=P@V
    Y0=Y@Q.T;Y1=Y@P.T
    check=np.max(abs(Y0-Y1[:,:-1]-Y1[:,[-1]]@trans[:,[0]].T))
    assert check<1.e-5
    W=np.flatnonzero(use)
    mo=np.array([0,1,2,3,near])
    ix=np.r_[mo,np.arange(len(Z),len(Z)+11)]
    # Inject an eclipse on the original detector, with varying phase.
    dep=flux[j]*np.clip(np.cos(np.arange(len(Y))*.315),0.,1.)
    fake=Y-dep[:,None]*V[:,0]
    d0=fake@Q.T-Y0
    d1=fake@P.T-Y1
    error=max(np.max(abs(d0+dep[:,None]*trans[:,0])),np.max(abs(d1[:,:-1])),np.max(abs(d1[:,-1]+dep)))
    assert error<1.e-5
    noise=np.sqrt((E[:,use].astype(float)**2)@(P[[1,near,-1]][:,use]**2).T)
    assert np.min(noise)>0.
    DEST.mkdir(exist_ok=True)
    table=[]
    for i in range(V.shape[1]):
        col=dict(sector=s,SID=SID,variant=i,dx=profiles[i,0],dy=profiles[i,1],
          wx=profiles[i,2],wy=profiles[i,3],shear=profiles[i,4],n=len(Y),x=pos[j,0],y=pos[j,1],x0=pos[0,0],y0=pos[0,1],
          distance=np.linalg.norm(pos[j]-pos[1]),flux=flux[j],proxy=proxy[j],included=V[use,i].sum(),slice=V[:,i].sum(),
          offset_s=np.median(sec),comparable=int(old['sha256']==meta['sha256']),raw=meta['sha256'],url=meta['url'],
          xerr=xerr,yerr=yerr,check=check,eps=c,injected=error,singular=sv,
          B=trans[1,i],A=trans[0,i],N=trans[near,i],freeB=fitted[1,i],freeA=fitted[0,i],freeN=fitted[near,i],M=fitted[-1,i],
          errB=np.median(noise[:,0]),errM=np.median(noise[:,-1]),scatter=mad(Y1[:,-1]))
        for a,w in zip(h['models'],weights):col[a]=w[1]@V[:,i]
        table.append(col)
    save(DEST/f'coeff_{s}.csv',table)
    np.savez_compressed(DEST/f'edge_{s}.npz',ystar=Y1[:,-1],before=trans[ix],after=fitted[np.r_[ix,-1]],ds=sec.astype('f4'),noise=noise.astype('f4'))
    print(s,len(Y),xerr,yerr,sv,error,'B per M',np.round(trans[1],4),'flux',flux[j],flush=True)
if __name__=='__main__':
    EPH=ephemeris()
    for v in sys.argv[2:]:reduce(Path(sys.argv[1]),int(v),EPH,release,True)
