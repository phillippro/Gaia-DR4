"""Select complete OI_VIS SCI extensions, excluding duplicate calibrated products.
No use of 2026 data. --fetch downloads only the public 2022-23 science and calibrators.
"""
from pathlib import Path
import numpy as np,hashlib,os,sys,csv,subprocess,warnings
from astropy.io import fits
D=Path(__file__).resolve().parent
ROOT=Path(os.environ.get('BD_CD_OIFITS',D/'archive_cd'))
def data():
    obs=list(csv.DictReader(open(D/'eso_cd.csv')))
    std=[r for r in csv.DictReader(open(D/'cd_comp.csv')) if ('STD' in r['target_name'] or '30003' in r['target_name']) and 'ADP.2025-' in r['access_url']]
    assert len(obs)==17 and len(std)==6
    return obs+std
def main(fetch,init):
    sources=data()
    selected=list(range(10))+list(range(17,23))
    out={};rows=[];ROOT.mkdir(parents=True,exist_ok=True)
    if not init:provenance={int(v['id']):v for v in csv.DictReader(open(D/'cd_prefixes.csv'))}
    for i in selected:
        d=sources[i];name=d['access_url'].split('?')[-1]
        assert float(d['t_min'])<60222 and name.startswith('ADP.')
        p=ROOT/f'cd_{i}.fits'
        if not p.is_file() and fetch:
            temp=p.with_suffix('.part')
            n=int(provenance[i]['bytes'])
            subprocess.run(['curl','-fsSL','--retry','3','--range','0-%s'%(n-1),'https://dataportal.eso.org/dataPortal/file/'+name,'-o',str(temp)],check=True)
            assert hashlib.sha256(temp.read_bytes()).hexdigest()==provenance[i]['sha256']
            temp.rename(p)
        sha=hashlib.sha256(p.read_bytes()).hexdigest()
        if not init:assert sha==provenance[i]['sha256']
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore',message='File may have been truncated.*')
            h=fits.open(p,memmap=False);z=h[0].header;o=h['OI_VIS',10]
            assert o.fileinfo()['datLoc']+o.fileinfo()['datSpan']<=p.stat().st_size
            assert abs(z['MJD-OBS']-float(d['t_min']))<.0001
            vis=o.data
            raw=z.get('ESO PRO REC1 RAW1 NAME')
            category=z['ESO PRO CATG'];swap=z['ESO INS SOBJ SWAP']=='YES'
            use=not category.endswith('_CALIBRATED')
            x=z['ESO INS SOBJ X'];y=z['ESO INS SOBJ Y']
            data0=vis['VISDATA'].copy()
            bad=vis['FLAG'].copy()|~np.isfinite(data0)|~np.isfinite(vis['VISERR'])|(abs(vis['VISERR'])<=0)
            rows.append(dict(id=i,product=name,bytes=p.stat().st_size,sha256=sha,category=category,raw=raw,swap=swap,
                used=int(use),mjd=float(d['t_min']),east=x,north=y,flagged=float(bad.mean()),nrow=len(data0),
                station='/'.join(str(z.get('ESO ISS CONF STATION%d'%j)) for j in range(1,5))))
            if use:
                tab=dict(xy=np.array([x,y]),u=vis['UCOORD'],v=vis['VCOORD'],t=vis['MJD'],
                    wl=h['OI_WAVELENGTH',10].data['EFF_WAVE'].astype(float)*1.e6,
                    raw=np.where(bad,0.,data0),err=np.where(bad,0.,abs(vis['VISERR'])),bad=bad,
                    order=vis['STA_INDEX'],swap=int(swap))
                for k,v in tab.items():out['i%d_%s'%(i,k)]=np.array(v)
            h.close()
    assert len({r['raw'] for r in rows if r['used']})==13
    if init:
        with open(D/'cd_prefixes.csv','w') as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    np.savez_compressed(D/'cd_coherent.npz',**out)
if __name__=='__main__':main('--fetch' in sys.argv,'--init' in sys.argv)
