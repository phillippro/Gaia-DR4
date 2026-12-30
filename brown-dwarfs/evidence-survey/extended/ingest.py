"""DR4 source and epoch checks for additional resolved pairs.
Run at the evidence-survey root. The G 239-25 jerk parameters enter
perspective motion only. All scan positions enter exactly once.
"""
from pathlib import Path
import importlib.util,sys,csv,hashlib
from astropy.time import Time
import math
P=Path(__file__).resolve().parent
D=P/'data';I=P/'input'
s=importlib.util.spec_from_file_location('tracks',P.parent/'paired'/'prepare.py')
a=importlib.util.module_from_spec(s);s.loader.exec_module(a)
read=a.read;save=a.save
def images():
    # Use a single wavelength per epoch to avoid repeated astrometry.
    # At the shared NICMOS visit use F207M. Allow for camera orientation and
    # scale, and for the inter-filter spread at the first CFHT epoch.
    source='https://arxiv.org/pdf/astro-ph/0409112#page=2'
    visit=[('1998-11-07','NICMOS','F207M',3025,114.17,1.,.02),
          ('2001-08-06','CFHT','Br_g',2906,111.0,6.,.2),
          ('2002-04-28','CFHT','Br_g',2890,110.1,10.,.2),
          ('2002-06-25','CFHT','H2',2870,110.2,10.,.2),
          ('2004-04-05','CFHT','H2',2810,108.4,8.,.3)]
    out=[]
    for date,cam,band,s,pa,sr,st in visit:
        t=Time(date+'T12:00:00',scale='utc').mjd
        ex=16 if date=='2001-08-06' else 0
        out.append(dict(key='g239',cam=cam,t=t+2400000.5-a.JD,mjd=t,sep=s,pa=pa,
           sigma_r=math.hypot(sr,.003*s,ex),sigma_t=s*math.radians(math.hypot(st,.15)),
           use='core',source=source,band=band,delta_sep=sr,delta_angle=st,day=date))
    save(I/'images.csv',out)
def main():
    targets=read(P/'targets.csv')
    ids=[r[q+'_id'] for r in targets for q in 'ab']
    assert len(ids)==len(set(ids)) and not (set(ids)&{r[q+'_id'] for r in read(P.parent/'paired'/'targets.csv') for q in 'ab'})
    a.P=P;a.D=D;a.I=I
    I.mkdir(exist_ok=True)
    assert (D/'epochs.csv').is_file()
    allrows=a.parse_csv()
    assert set(ids)==set(allrows)
    history=[];stats=[];links=[]
    path=P.parents[1]/'companion-data'/'results'/'gaia_transits.csv'
    rv=read(path)
    cats=read(D/'gaia.csv')
    assert set(ids)=={r['source_id'] for r in cats}
    keys={a[q+'_id']:(a['key'],q) for a in targets for q in 'ab'}
    for x in cats:
        if not x['parallax']:
            assert keys[x['source_id']]==('g239','a')
            y,=[r for r in read(D/'nss_acceleration_astro.csv') if r['source_id']==x['source_id'] and r['solution_type']=='JerkColour']
            for k in ('parallax','pmra','pmdec'):
                assert not x[k]
                x[k]=y[k]
    save(I/'perspective.csv',cats)
    nss=[]
    for r in read(D/'nss_two_body_orbit.csv'):
        k,b=keys[r['source_id']]
        if k=='j1743' and r['solution_type']!='AstroSpectroSB1':continue
        assert b=='a'
        nss.append(dict(key=k,body=b.upper(),**r))
    assert len(nss)==3
    save(I/'nss.csv',nss)
    images()
    for r in targets:
        k=r['key'];pair=[r[q+'_id'] for q in 'ab']
        blocks,st=a.science(k,pair,allrows,history)
        stats+=st;save(I/(k+'.csv'),sorted(blocks,key=lambda x:(x['mode'],x['day'])))
        rows=[x for x in rv if x['source_id'] in pair]
        assert all(x['source_id']==pair[0] for x in rows)
        links+=[dict(key=k,**x) for x in rows]
        print(k,[(x['body'],x['n'],x['n_flag']) for x in st if x['mode'] in ('all','standard')],len(rows),flush=True)
    source=D/'epochs.csv'
    uri='https://gea.esac.esa.int/data-server/data?ID='+','.join(ids)+'&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA'
    assert len(stats)==len(ids)*5 and all(x['max_csv_al'] is not None for x in stats)
    files=[(source,uri),(path,'../../companion-data/results/gaia_transits.csv')]
    for x in sorted(D.glob('*.adql')):
        files.append((x.with_suffix('.csv'),'https://gea.esac.esa.int/tap-server/tap/sync ('+x.name+')'))
    history+=[dict(file=f.name,url=u,sha256=a.digest(f),size=f.stat().st_size) for f,u in files]
    save(P/'inputs.csv',history);save(P/'visits.csv',stats)
    save(I/'stellar_rv.csv',links)
if __name__=='__main__':main()
