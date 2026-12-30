"""Candidate J and L' images of G 124-62 BC from the Gemini archive.

Identify objects separately from every pointing. The 20 s J acquisition
and both 60 s exposures are also measured separately. Counters from
readout are per coadd. No subpixel upsampling in fitting.
"""
from niri_prepare import *
def extract(root):
    desc={r['name']:r for r in rd(W/'niri.csv')if r['key']=='w02'}
    h=rd(ST/'thermal.csv')
    y=np.stack([readout(root/'niri'/desc[r['file']]['file'],desc[r['file']])[0]for r in h])
    long=np.array([r['filt'].startswith('Lprime')for r in h])
    assert sum(long)==8 and len(h)==11
    start={r['file']:np.array([int(r['x']),int(r['y'])]) for r in rd(ST/'peaks_w02.csv')if r['rank']=='0'}
    info=[];out=[];raw=[]
    ax=np.arange(-52,53);X,Y=np.meshgrid(ax,ax);R=np.hypot(X,Y)
    for i,r in enumerate(h):
        b=long[i]
        if b:
            p=start[r['file']]
            other=[j for j,d in enumerate(h)if long[j] and np.linalg.norm(p-start[d['file']])>120.]
        else:
            p=None
            other=[2]if i<2 else [1]
        # Median dark and sky subtraction on the same chip. The 20 s
        # acquisition is treated with an exposure-scaled J sky.
        a=y[i]
        bg=np.median(y[other],axis=0)
        k=min(1.,float(r['sec'])/float(h[other[0]]['sec'])) if not b else 1.
        im=a-bg*k
        if not b:
            z=gaussian_filter(median_filter(im,3),5.)
            central=z[100:-100,100:-100]
            p=np.unravel_index(np.argmax(central),central.shape)
            p=np.asarray(p)[::-1]+100
        sig=stamp(im,p,52);src=stamp(a,p,52)
        bg=np.median(sig[R>40.])
        sm=gaussian_filter(median_filter(sig-bg,3),3.)
        w=sm.max()
        n=np.median(abs(sig[R>40.]-bg))*1.4826
        use=R<29.
        a1=(sm*use).sum()
        C=(np.stack([X,Y]).reshape(2,-1)*(sm*use).ravel())@np.stack([X,Y]).reshape(2,-1).T/a1
        eig,U=np.linalg.eigh(C)
        V=np.array([[float(r[f'cd{i}_{j}'])if f'cd{i}_{j}'in r else float(r[f'cd{i}{j}'])for j in [1,2]]for i in [1,2]])
        axis=V@U[:,-1]
        out.append(sig);raw.append(src)
        info.append(dict(i=i,file=r['file'],date=r['date'],sec=r['sec'],band=r['filt'],x=p[0],y=p[1],
             use=' '.join(map(str,other)),scale=k,sky=bg,sigma=n,peak=w,flux=a1,pa_major=np.degrees(np.arctan2(*axis))%180.,
             minor=eig[0],major=eig[1]))
        print(i,p,tuple(np.round([w,n,np.sqrt(max(eig[0],0.)),np.sqrt(max(eig[1],0.)),info[-1]['pa_major']],2)),flush=True)
    save(ST/'bc_cut.csv',info)
    np.savez_compressed(ST/'bc_cut.npz',im=np.array(out,np.float32),raw=np.array(raw,np.float32))
if __name__=='__main__':extract(Path(sys.argv[1]))
