"""Small native-pixel fields for the resolved BC pair of G 124-62.

The F814W images are used to identify the pair independently in each
HST visit. Guide the fainter observations in the same visit via the
calibrated WCS. The acceptance checks do not use expected position angle.
"""
from ao_hst import *
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import median_filter,maximum_filter,gaussian_filter
from ao_find import patch
from collections import defaultdict
S=A/'stamps'
def search(a):
    z=a[285:550,285:550].astype(float)
    w=gaussian_filter(median_filter(z,2),1.)
    w-=np.median(w);w[:3]=w[-3:]=0.;w[:,:3]=w[:,-3:]=0.
    sd=1.4826*np.median(abs(w))
    p=np.argwhere((w==maximum_filter(w,7))&(w>sd*12.))
    sep=np.linalg.norm(p[:,None]-p[None],axis=-1)
    h=w[tuple(p.T)]
    q=np.where((sep>=4.)&(sep<=14.),np.minimum.outer(h,h)**2/np.maximum.outer(h,h),0.)
    i,j=np.unravel_index(np.argmax(q),q.shape)
    assert i!=j
    return np.rint(.5*(p[i]+p[j])+284.5).astype(int)[::-1],q[i,j]/sd,sep[i,j]
def fields(root):
    folder=root/'nirc2'/'w02pc';files=rd(LOG)
    groups=defaultdict(list)
    for row in files:groups[row['file'][:6]].append(row)
    data=[];rows=[]
    for label,group in groups.items():
        candidates=[]
        for r in group:
            p=folder/r['file'];assert sha(p)==r['hash']
            with fits.open(p)as f:
                h=f[0].header;s=f[1]
                assert s.header['DETECTOR']==1
                band=h['FILTNAM1']or h['FILTNAM2']
                if band!='F814W':continue
                xy,score,sep=search(s.data)
                sky=WCS(s.header).all_pix2world([xy.astype(float)],0)[0]
                print(label,r['file'],xy,'quality',round(float(score),1),round(float(sep),1),flush=True)
                candidates.append((score,r['file'],sky,sep))
        _,name,ref,sep=max(candidates,key=lambda a:a[0])
        for r in group:
            with fits.open(folder/r['file'])as f:
                info=f[0].header;h=f[1].header
                w=WCS(h)
                xy=np.rint(w.all_world2pix([ref],0)[0]).astype(int)
                chip=1
                if not np.all((xy>120)&(xy<680)):
                    chip=2;h=f[2].header;w=WCS(h)
                    xy=np.rint(w.all_world2pix([ref],0)[0]).astype(int)
                assert h['DETECTOR']==chip and np.all((xy>120)&(xy<680))
                x,y=xy
                mjd=.5*(info['EXPSTART']+info['EXPEND'])
                d=patch(f[chip].data,x,y,r=21)
                data.append(d)
                row=dict(i=len(rows),file=r['file'],ref=name,date=info['DATE-OBS'],mjd=mjd,pa=h['ORIENTAT'],filter=info['FILTNAM1']or info['FILTNAM2'],
                         x=x,y=y,chip=chip,cam='pc'if chip==1 else 'wf2',exp=info['EXPTIME'],distortion=h.get('IDCTAB',info.get('IDCTAB','')),sep_rough=sep)
                rows.append(row)
    assert len(rows)==26 and len(groups)==6
    save(S/'w02pc.csv',rows)
    np.savez_compressed(S/'w02pc.npz',raw=np.array(data))
def keck(root):
    q=[r for r in rd(A/'peaks_w02w.csv')if r['rank']=='0']
    j=[int(z['index'])for z in q]
    assert len(q)==167
    with np.load(root/'nirc2/w02w/chips.npz')as d:
        np.savez_compressed(S/'w02w.npz',**{v:d[v][j,30:73,30:73].copy()for v in ['raw','bg']})
    save(S/'w02w.csv',q)
def finish(root,k):
    x=rd(S/f'{k}.csv')
    rows=[]
    cases=rd(A/f'solutions/w02_fit_{k}.csv')
    if k=='w02w'and (A/'solutions/w02_halo_w02w.csv').exists():cases+=rd(A/'solutions/w02_halo_w02w.csv')
    for r in cases:
        h=x[int(r['idx'])]
        assert r['i']==h['i']
        if not int(r['valid']):continue
        t=np.array([[float(r[z+str(i)])for z in ('x','y')]for i in (1,2)])
        if k=='w02pc':
            hst=fits.getheader(root/'nirc2/w02pc'/h['file'],int(h['chip']))
            w=WCS(hst)
            coords=t+np.array([float(h['x']),float(h['y'])])
            def offsets(z):
                return (z[1]-z[0])*np.array([np.cos(np.radians(z[:,1].mean())),1.])*3.6e6
            rel=offsets(w.all_pix2world(coords,0));unc=offsets(w.wcs_pix2world(coords,0))
        else:
            from ao_scale import location
            a=dict(h,pa=float(h['pa'])-.252)
            rel=np.diff(location(root,a,t.T),axis=1)[:,0]
            unc=np.diff(location(root,h,t.T,mode='raw',refract=False),axis=1)[:,0]
        # Label by half-plane for aggregation within these visits. Record
        # the brightness of the north-west member relative to the other.
        sign=1. if rel[1]-rel[0]>0. else -1.
        delta=sign*float(r['dm'])
        def angle(z):return np.degrees(np.arctan2(*z))%360.
        a=dict(key='w02',cam=h['cam'],filter=h['filter'],date=h['date'],mjd=h['mjd'],pa=h['pa'],file=h['file'],**r)
        a.update(E=sign*rel[0],N=sign*rel[1],sep=np.linalg.norm(rel),theta=angle(sign*rel),
                 sep_raw=np.linalg.norm(unc),theta_raw=angle(sign*unc),dmag=delta,quad=int(sign))
        rows.append(a)
    save(A/f'{k}_relative.csv',rows,list(dict.fromkeys(k for r in rows for k in r)))
if __name__=='__main__':
    root=Path(sys.argv[1])
    if sys.argv[2]=='prepare':keck(root);fields(root)
    else:
        for k in sys.argv[3:]:finish(root,k)
