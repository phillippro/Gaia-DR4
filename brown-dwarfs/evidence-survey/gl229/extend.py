"""Prepare the expanded Gl 229 set and independently check repeated April products.
The repeated data are excluded from the additional sample. Keep low quality
channels only in the archive and apply the same rank/flag cuts as in 2024.
"""
from phase_data import D,decode,write
from clocks import read,corrected
import numpy as np,sys
def compare(data,k,old,j):
    w=data['wave'];z=old['wave'][j]
    dist=abs(z[None]-w[:,None]);match=dist.argmin(1)
    diff=w-z[match]
    def prev(key):return old[key][j][:,match]
    band=data['band']&(abs(diff)<1.2e-9)
    keep=data['good']&prev('good')&band[None,:]
    assert np.array_equal(data['T'],old['T'][j])
    d=data['phi']-prev('phi');d-=np.round(d/360.)*360.
    assert keep.sum()>50
    dd=d[keep];s=prev('err')[keep];w=data['err'][keep]
    return dict(index=k,reference=j,n_common=keep.sum(),n_band=band.sum(),
         agreement=np.mean(data['good'][:,band]==prev('good')[:,band]),dt_s=86400.*(data['tm']-old['tm'][j]),
         max_dUV_m=np.max(abs(data['uv']-old['uv'][j])),median_dwave_nm=np.median(diff[band])*1.e9,
         max_dwave_nm=np.max(abs(diff[band]))*1.e9,median_dphi=np.median(dd),mad_dphi=np.median(abs(dd)),
         p95_abs_dphi=np.percentile(abs(dd),95.),rms_dphi=np.sqrt(np.mean(dd**2)),
         median_error_new=np.median(w),median_error_orig=np.median(s),mad_original_sigma=np.median(abs(dd/s)),
         rms_original_sigma=np.sqrt(np.mean((dd/s)**2)),p95_original_sigma=np.percentile(abs(dd/s),95.))
def build(live='check',keep=()):
    with np.load(D/'closures.npz',allow_pickle=False) as f:orig=dict(f)
    assert len(orig['tm'])==22 and np.all(np.diff(orig['tm'])>0.)
    prod=D.parent/'gravity'/'productsgl.csv'
    inventory=read(prod) if prod.exists() else []
    out=[];logs=[];comparisons=[];ixnew=[]
    for a in inventory:
        k=int(a['ix'])
        path='oifits/'+a['raw']+'_dualscivis.fits'
        decode((D/path).read_bytes(),path,out,logs,allow_partial=k>=8)
        assert logs[-1]['sha256']==a['vis_sha']
        raw=out[-1]
        j=np.flatnonzero(abs(orig['t0']-raw['t0'])<1.e-4)
        seen=len(j)>0
        assert seen==(k<2)
        n=raw['good'][:,raw['band']].sum(0)
        use=np.count_nonzero(n>=3)>10
        # The test exposures may replace matched originals in a control,
        # but are never new timestamps.
        logs[-1].update(ix=k,raw=a['raw'],sky=a['sky'],control=seen,
                         good_channels_enough=use,original_id=j[0] if seen else '',new=int(use and not seen))
        if seen:
            comparisons.append(compare(raw,k,orig,j[0]))
            print('control',comparisons[-1],flush=True)
        elif use:ixnew.append(len(out)-1)
    if logs:write('late_quality',logs)
    if comparisons:write('late_repeat',comparisons)
    if live=='check':return
    if live=='legacy':idx=[]
    elif live=='repeat':
        idx=[]
        assert len(comparisons)>=1
        for r in comparisons:
            j=next(l['id'] for l in logs if l['ix']==r['index'])
            for key in out[j]:orig[key][r['reference']]=out[j][key]
    elif live in ('dec','feb','all','subset'):
        idx=[]
        for i in ixnew:
            if live=='dec' and logs[i]['ix']>=8:continue
            if live=='feb' and logs[i]['ix']<8:continue
            if live=='subset' and logs[i]['ix'] not in keep:continue
            idx.append(i)
        if live=='dec':assert sum(r['ix'] in range(2,8) for r in logs)==6
        if live=='feb':assert sum(r['ix'] in range(8,16) for r in logs)==8
        if live=='all':assert len(logs)==16
    else:raise ValueError(live)
    d=dict(orig)
    if len(idx):
        for key in out[0]:
            a=np.stack([out[i][key] for i in idx])
            assert a.shape[1:]==d[key].shape[1:],(key,a.shape,d[key].shape)
            d[key]=np.concatenate((d[key],a))
    n=len(d['tm'])
    d['epoch']=np.unique(np.floor(d['tm']-.5),return_inverse=True)[1].ravel()
    assert len(d['epoch'])==n and len(np.unique(d['t0']))==n
    assert np.all(np.diff(d['tm'])>0.)
    d['bary']=corrected(d)
    name=live if live!='subset' else 'sub'+'_'.join(map(str,keep))
    np.savez_compressed(D/('closures_'+name+'.npz'),**d)
    print(name,n,np.bincount(d['epoch']),'barycentric correction, seconds',np.round(86400.*(d['bary']-d['tm']),2))
if __name__=='__main__':build(sys.argv[1],list(map(int,sys.argv[2:])))
