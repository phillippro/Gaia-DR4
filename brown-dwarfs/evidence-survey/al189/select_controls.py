"""Select the field before retrieving any epoch astrometry.
No RUWE or fit statistic enters the selection.
"""
import csv,sys
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent/'field'
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def save(p,r):
    with open(p,'w') as f:
        w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
def select(key,output):
    ids={'al189':'4649547258951535232','k1':'4992141475709008128'}
    F=D if key=='al189' else D.parents[1]/'wide/k1/field'
    a=read(F/(output+'.csv'))
    target,=[r for r in a if r['source_id']==ids[key]]
    assert len(a)<10000
    for r in a:
        r['arcsec']=np.hypot((float(r['ra'])-float(target['ra']))*np.cos(np.deg2rad(float(target['dec']))),
                  float(r['dec'])-float(target['dec']))*3600.
        r['g']=float(r['phot_g_mean_mag'])
        r['col']=r['g']-float(r['phot_rp_mean_mag'] or np.nan)
    rows=[r for r in a if r['parallax'] and r['source_id']!=ids[key] and
          (19.5<r['g']<21.0 if key=='al189' else abs(r['g']-target['g'])<.75) and np.isfinite(r['col'])]
    if output=='red':
        rows=[r for r in rows if r['arcsec']>126.1 and abs(r['col']-target['col'])<.36 and abs(r['g']-target['g'])<.52]
    rows.sort(key=lambda r:(r['arcsec'],r['source_id']))
    if output=='red':rows=rows[:96]
    assert rows
    requests=[]
    rem=10
    for i in range(0,len(rows),rem):
        a=rows[i:i+rem]
        url='https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&RELEASE=Gaia+DR4&ID='+','.join(r['source_id'] for r in a)+'&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA'
        name='%s_%02d.votable'%(output,i//rem)
        for r in a:r['file']=name
        requests.append(dict(file=name,url=url,n=len(a)))
    save(F/(output+'_sample.csv'),rows)
    save(F/(output+'_requests.csv'),requests)
    print(key,len(rows),len(requests),flush=True)
if __name__=='__main__':select(*sys.argv[1:])
