import csv,math
from pathlib import Path
import numpy as np
def read(path):
    with open(path,encoding='utf-8-sig',errors='replace') as f:
        return list(csv.DictReader(s for s in f if not s.startswith('#')))
def write(path,rows):
    with open(path,'w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
def pos(a,year=2000):
    dec=float(a['dec'])
    f=(year-2017.5)/3600000
    return float(a['ra'])+f*float(a['pmra'])/math.cos(math.radians(dec)),dec+f*float(a['pmdec'])
targets=read('../validation_targets.csv')
stars={a['source_id']:a for a in read('raw/gaia.csv')}
assert len(stars)==len(targets)==48 and all(t['source_id'] in stars for t in targets)
def closest(ra,dec,year=2000):
    return min((math.hypot((x-ra)*math.cos(math.radians(y)),y-dec)*3600,k) for k,a in stars.items() for x,y in [pos(a,year)])
if __name__=='__main__':
    for year in [1991.25,2000,2016,2017.5]:
        write(f'queries/targets{year}.csv',[dict(sid=t['source_id'],x=round(pos(stars[t['source_id']],year)[0],9),y=round(pos(stars[t['source_id']],year)[1],9)) for t in targets])
    import sys
    if len(sys.argv)==1:
        print('Using the published HGCA matches. To rebuild them, supply the HGCA EDR3 CSV path.')
        sys.exit(0)
    hg=read(sys.argv[1])
    ra,dec=[np.array([float(h[k]) for h in hg]) for k in ('gaia_ra','gaia_dec')]
    out=[]
    for t in targets:
        k=t['source_id']
        x,y=pos(stars[k],2016)
        d=np.hypot((ra-x)*math.cos(math.radians(y)),dec-y)*3600
        i=np.nanargmin(d)
        if d[i]<5:out.append(dict(sid=k,sep_arcsec=round(d[i],4),**hg[i]))
    if out:write('results/hgca.csv',out)
    print('HGCA matches',len(out))
    for a in out:print(a['sid'],a['hip_id'],a['sep_arcsec'],a['radial_velocity_source'],a['chisq'])
