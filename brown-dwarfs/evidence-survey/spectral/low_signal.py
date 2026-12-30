"""Why reject 2024-10-21? Assess both raw beams with a fixed trace.

Train spatial coordinates from the other nights only. Do not change any
acceptance cut. Work in the dispersed detector coordinates, never on
interpolated spectra. The noise is measured at blank spatial offsets and
also from second differences along the wavelength axis.
"""
from nod_reduce import *
def audit():
    n=12
    index,headers,frames=pair(n)
    rows=[];meta=[];samples=[]
    data=[r for z in sorted(O.glob('trace_??.csv')) if z.stem!='trace_12' for r in read(z)]
    for m,head in enumerate(headers):
        file=RAW/head['ARCFILE']
        meta.append(dict(ix=n,beam=m,name=file.name,bytes=file.stat().st_size,sha=sha(file),nod=head['ESO SEQ NODPOS'],
                      exptime=head['EXPTIME'],slit=head['ESO INS SLIT1 WID'],angle=head['ESO INS1 DROT POSANG']))
        for h in range(21):
            d=h%3;q=h//3
            img=frames[d] if m==0 else -frames[d]
            default=strip(img,POS[d,q]+m*THROW[q])
            good=[r for r in data if int(r['beam'])==m and int(r['h'])==h]
            assert len(good)==22
            x=np.arange(2048)
            cx=np.median([[float(r[k]) for k in ('start','center','end')] for r in good],axis=0)
            center=np.polyval(np.polyfit([0,1024,2047],cx,2),x)
            ff=np.arange(-33,34)
            k=ff[:,None]+np.rint(center).astype(int)[None,:]
            z=k-center
            a=img[k,x[None,:]].astype(float)
            side=(abs(ff)>18)
            sky=np.nanmedian(a[side],axis=0)
            f=a-sky
            sig=robust(f[side])
            ok=np.isfinite(f)&(abs(f)<22.*sig)
            def extract(offset):
                Y=np.exp(-.5*((z-offset)/2.2)**2)*(np.abs(z-offset)<8.)
                Y/=Y.sum(0)
                a=ok*(abs(z-offset)<13.)
                W=a*(Y-np.sum(Y*a,0)/np.maximum(a.sum(0),1))
                signal=np.nansum(np.where(ok,f,0.)*W,0)/np.maximum((Y*W).sum(0),.001)
                v=robust(np.diff(signal,n=2))/np.sqrt(6.)
                return signal,np.nanmedian(signal),v
            group=[extract(i) for i in np.arange(-6,7)]
            sn=[v[1]/v[2] for v in group]
            b=np.argmax([u[1] for u in group]);signal,val,noise=group[b]
            blank=[extract(i) for i in (-19,19)]
            row=dict(ix=n,beam=m,h=h,accepted=default is not None,nominal_center=cx[1],
               peak_offset=b-6,sky_per_pixel=sig,snr_0=sn[6],snr_best=sn[b],snr_peak=max(sn),
               snr_blank=max(abs(v[1]/v[2]) for v in blank),peak_counts=val,
               noise=noise,default_snr=default[1]['sn'] if default else '')
            rows.append(row);samples.append((signal,group[6][0]))
    a=O/'faint.npz'
    np.savez_compressed(a,flux=samples)
    for r in meta:r.update(extraction_sha=sha(a),accepted=sum(v['accepted'] for v in rows),
                          total=len(rows),min_good=16,adopted=False)
    save(O/'faint_frames.csv',meta)
    save(O/'faint_test.csv',rows)
    print(meta[0]['accepted'])
    for m in (0,1):
        print(m,[(k,round(np.median([r[k] for r in rows if r['beam']==m]),3)) for k in ['peak_offset','snr_0','snr_best','snr_peak','snr_blank']])
if __name__=='__main__':audit()
