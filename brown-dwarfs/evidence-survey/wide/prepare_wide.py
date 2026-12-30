"""Rebuild the Gaia inputs from ESA epoch records and verify their consistency.
Reuse only the data adapters, without importing any inferred periods or orbital fits.
"""
from pathlib import Path
import sys,csv,hashlib,subprocess
from astropy.time import Time
import numpy as np
W=Path(__file__).resolve().parent
sys.path.insert(0,str(W.parent/'al189'))
from wrap import wrap,table
from prepare import read,save,digest,assemble,JD
systems={'k1':['4992138830007506048','4992141475709008128'],
         'g1048':['5125414998097353600','5125415028162047488'],
         'm1510':['6212595980928732032','6212595980924278144']}
ratio={'k1':.103/.079,'g1048':.77/(65./1047.35),'m1510':.0663/(41.79/1047.35)}
def collect(name):
    base=W/name;d=base/'data';ids=systems[name]
    src=W.parents[1]/'companion-data';sources=[];cats=[]
    for p in sorted((src/'raw').glob('catalog_*.csv')):
        keep=[r for r in read(p) if r['source_id'] in ids]
        if keep:
            sources.append(dict(src=str(p.relative_to(src)),dst='sources.csv',n=len(keep),sha256=digest(p)))
            cats+=keep
    assert len(cats)==2
    save(d/'sources.csv',cats)
    for f,out in [('input/scans.csv','scans.csv'),('results/gaia_transits.csv','gaia.csv'),
            ('results/companion_rvs.csv','velB.csv'),('results/primary_rvs.csv','velA.csv'),
            ('results/imaging_positions.csv','images.csv')]:
        rows=[r for r in read(src/f) if r['source_id'] in ids]
        if not rows:continue
        save(d/out,rows)
        sources.append(dict(src=f,dst=out,n=len(rows),sha256=digest(src/f)))
    for f in sorted(d.glob('*votable')):
        sid,t=f.stem.split('_',1)
        url='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE='+t+'&RELEASE=Gaia+DR4&ID='+sid+'&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA'
        sources.append(dict(src=url,dst=f.name,n=len(table(f)[1]),sha256=digest(f)))
    for a in sources:a['dst_hash']=digest(d/a['dst'])
    save(d/'inputs.csv',sources)
def velocity(name):
    d=W/name/'data';rows=[]
    for tag,file in [('B','velB'),('A','velA'),('A','gaia')]:
        if not (d/(file+'.csv')).exists():continue
        for r in read(d/(file+'.csv')):
            assert systems[name]['AB'.index(tag)]==r['source_id']
            if file=='velB':
                v,e=float(r['rv_kms']),float(r['sigma_kms'])
                instrument=r['instrument'];jd=float(r['epoch'])
                # Keep original HJD labels for the published legacy
                # measurements. A few seconds are negligible at 10+ day periods.
                if r['time_standard']=='BJD_TDB':t=Time(jd,scale='tdb',format='jd').tcb.jd-JD
                else:
                    assert r['time_standard'].startswith('HJD')
                    t=jd-JD
                prior=float(r['calibration_prior_kms'] or 0.)
            elif file=='velA':
                v,e=float(r['rv_ms'])/1000.,float(r['work_ms'])/1000.
                instrument=r['catalogue'];prior=0.
                assert instrument in ('har','har2')
                t=Time(float(r['bjd']),format='jd',scale='tdb').tcb.jd-JD
            else:
                if r['rv_validity_flag']!='true' or r['rv_outlier']!='no' or r['rv_assumed_sb2']!='false':continue
                v,e=float(r['rv_kms']),float(r['sigma_kms']);prior=0.
                t=float(r['bjd_tcb'])-JD;instrument='Gaia'
            assert np.isfinite(t+v+e) and e>0
            rows.append(dict(source=tag,inst=instrument,t=t,y=v,s=e,prior=prior))
    save(d/'vel.csv',rows)
    from collections import Counter
    print(name,Counter(a['inst'] for a in rows),flush=True)
def generic(n):
    src=W.parent/'spectral'/'astro'/'fit_pair.py'
    for alt in ('linear','radial'):
        r=W/n/alt
        if r.exists():continue
        cmd=[sys.executable,'../spectral/astro/fit_pair.py',n+'/data/A_single.xml',n+'/data/B_single.xml',
            '--ids',*systems[n],'--out',n+'/'+alt,'--scan','10','1000','--seed','4701','--trials','9999']
        if alt=='radial':cmd.extend(['--mass-ratio',str(ratio[n])])
        subprocess.run(cmd,cwd=W,check=True)
if __name__=='__main__':
    for name,ids in systems.items():
        base=W/name;d=base/'data'
        if '--capture' in sys.argv:collect(name)
        wrap(d,ids);assemble(d,ids,base,False)
        velocity(name)
        if '--generic' in sys.argv:generic(name)
