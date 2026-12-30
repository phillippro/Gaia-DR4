"""Compare reductions on the same spacecraft, keeping pipelines separate.

Read the DV ephemeris before looking at later sectors. No pipeline
provides an independent photometric prior on the other extractions.
"""
from select_list import *
from us_k2 import rawcheck
from ffi_pack import combine
from astropy.io import fits
import numpy as np,hashlib,subprocess
U=P/'ffi';A=D/'field'/'other'
def get(f,url):
    if f.exists():return
    part=f.with_suffix('.part')
    subprocess.run(['curl','-fL','-sS','--max-time','360','--retry','1','-o',str(part),url],check=True)
    assert part.stat().st_size>400
    part.rename(f)
def manifest():
    A.mkdir(exist_ok=True)
    todo=[];out=[]
    for r in rd(U/'archives.csv'):
        k=r['key'];tic=r['tic']
        f=A/(k+('tic.tsv'if r['table']=='tic'else '_mast.csv'))
        get(f,r['url'])
        if r['table']=='tic':continue
        for row in rd(f):
            url=row['access_url']
            name=url.split('/')[-1]
            if row['target_name']!=tic or not name.endswith(('_llc.fits','-s_lc.fits','_dvt.fits')):continue
            if not('hlsp_qlp'in name or name.startswith('tess')):continue
            assert url.startswith('https://mast.stsci.edu/api/') and name[0].isalpha()
            f=A/name
            get(f,url);kind='QLP' if 'hlsp_'in name else ('DV'if '_dvt'in name else 'SPOC')
            todo.append((k,tic,kind,f,url))
    assert len(todo)==len(set(r[3]for r in todo))==23
    return todo
def handle(z):
    k,tic,kind,f,url=z
    with fits.open(f)as h:
        labels=[v.name for v in h]
        checks=[]
        for j,v in enumerate(h):
            if 'CHECKSUM' in v.header:
                ck=rawcheck(f,v) if 'DATASUM'not in v.header else v.verify_checksum()
                assert ck==1,(f,j,ck)
                checks.append(j)
        g=h[0].header;a=h[1].header;r=h[1].data
        assert str(g['TICID'])==tic and a['BJDREFI']==2457000 and a['TIMESYS']=='TDB'
        dt=a['TIMEDEL']
        meta=dict(key=k,tic=tic,source=kind,sector=g.get('SECTOR',''),name=f.name,bytes=f.stat().st_size,
             sha256=hashlib.sha256(f.read_bytes()).hexdigest(),url=url,n=len(r),hdus=len(h),checks=len(checks),
             seconds=dt*86400.,mag=g['TESSMAG'],crowding=a.get('CROWDSAP',''),fraction=a.get('FLFRCSAP',''))
        if kind=='DV':
            assert g['NUMTCES']==1 and a['NTRANS']==2
            dv=dict(key=k,tic=tic,**{s:a[s]for s in ['TPERIOD','TEPOCH','TDEPTH','TSNR','TDUR','INDUR','NTRANS']})
            save(U/'dv_ephemeris.csv',[dv])
            data=dict(time=r['TIME'],phase=r['PHASE'],init=r['LC_INIT'],det=r['LC_DETREND'],model=r['MODEL_INIT'],
                      pdcsap=h[2].data['PDCSAP_FLUX'],flags=h[2].data['QUALITY'])
            v=np.isfinite(data['time']+data['init'])
            assert sum(v)>1000
            np.savez_compressed(U/'dv_w33.npz',**{k:b[v] for k,b in data.items()})
            meta['kept']=sum(v);meta['column']='LC_INIT'
            return meta,{}
        if kind=='SPOC':col='PDCSAP_FLUX'
        else:col='KSPSAP_FLUX'if 'KSPSAP_FLUX'in r.names else 'DET_FLUX'
        t=r['TIME'].astype(float);x=r[col].astype(float);y=r['SAP_FLUX'].astype(float)
        ok=np.isfinite(t+x+y)&(r['QUALITY']==0)
        assert sum(ok)>200 and min(np.diff(t[ok]))>0.
        med=np.median(x[ok]);raw=np.median(y[ok]);sec=int(meta['sector'])
        assert med>0 and raw>0
        meta.update(kept=sum(ok),column=col,median=med,sap=raw,first=t[ok][0],last=t[ok][-1])
        # Normalize once per sector. Retain raw and corrected aperture
        # photometry, using the same time selection for each.
        p=np.c_[x/med-1.,y/raw-1.]
        active=ok.copy()
        off,n,av=combine(t[:,None],dt,active)
        stamp=f'{k}_{kind}_{sec}'
        data=dict(t=av(t),dt=dt,n=n.astype('i1'),off=off.astype('i4'),z=av(p).astype('f'))
        if kind=='SPOC':
            for v in ('SAP_FLUX_ERR','PDCSAP_FLUX_ERR','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2'):
                assert v in r.names
        meta['bins']=len(n)
        return meta,{stamp+'_'+k:x for k,x in data.items()}
def build():
    files=manifest();tab=[];d={}
    for f in files:
        r,v=handle(f)
        tab.append(r);d.update(v)
        print(r['key'],r['source'],r['sector'],r['n'],r['kept'],r['checks'],flush=True)
    assert len(d)==22*5
    np.savez_compressed(U/'pack/archive.npz',**d)
    save(U/'archive_data.csv',tab,list(dict.fromkeys(k for r in tab for k in r)))
    print(sum(r['kept']for r in tab if r['source']=='SPOC'),sum(r['kept']for r in tab if r['source']=='QLP'))
if __name__=='__main__':build()
