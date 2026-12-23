"""Audit cross-release repeat spectra for the two priority sources. No new epochs are created.
From the output directory, run python archive_checks.py to query or reuse cached raw responses.
"""
from pathlib import Path
import csv, statistics, xml.etree.ElementTree as ET
import requests, time
stars={'17':('1956818887114347904',334.614725026553,38.847692153532485),
       '12':('3675257498632709248',190.96919846474947,-8.530288682941126)}

def get(n,url,q):
    f=Path('raw')/n
    f.parent.mkdir(exist_ok=True)
    if f.exists():return f.read_text(encoding='utf-8-sig')
    for attempt in range(4):
        try:
            r=requests.get(url,params=q,timeout=100)
            r.raise_for_status()
            if b'QUERY_STATUS=ERROR' in r.content:raise ValueError('query error')
            f.write_bytes(r.content)
            return f.read_text(encoding='utf-8-sig')
        except Exception:
            if attempt==3:raise
            time.sleep(2**attempt)

def sql(dr,q,f):
    raw=get(f,f'https://skyserver.sdss.org/dr{dr}/SkyServerWS/SearchTools/SqlSearch',dict(cmd=q,format='csv'))
    assert raw.startswith('#Table1')
    return list(csv.DictReader(raw.splitlines()[1:]))
def tap(q):
    return dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)
def write(f,rows):
    with open(f,'w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=rows[0].keys())
        w.writeheader();w.writerows(rows)
def check():
    visits=[];checks=[];means=[]
    for i,(sid,ra,dec) in stars.items():
        q=f'ra between {ra-.001} and {ra+.001} and dec between {dec-.001} and {dec+.001}'
        for dr in range(12,18):
            rows=sql(dr,f'select top 100 * from apogeeVisit where {q}',f'ap{dr}_{i}.csv')
            if i=='17':
                assert not rows
                continue
            rows.sort(key=lambda x:x['mjd'])
            assert [int(r['mjd']) for r in rows]==[55934,56019,56080,56081]
            vs=[]
            for r in rows:
                assert r['apogee_id']=='2M12435260-0831484'
                visits.append(dict(source_id=sid,instrument='APOGEE',release=dr,epoch=r['mjd'],v_kms=r['vhelio'],s_kms=r['vrelerr']))
                vs.append(float(r['vhelio']))
            means.append(dict(instrument='APOGEE',release=dr,n=len(vs),mean=statistics.mean(vs),sd=statistics.stdev(vs)))
        rep=[]
        for table in ['mwm_apogee_allvisit','mwm_boss_allvisit','specObjAll']:
            rows=sql(20,f'select top 100 * from {table} where {q}',f'dr20{i}{table}.csv')
            rep.append(len(rows))
            if rows:
                assert i=='12' and table=='mwm_apogee_allvisit'
                assert sorted((r['mjd'],float(r['v_rad'])) for r in rows)==sorted((r['epoch'],float(r['v_kms'])) for r in visits if r['release']==17)
        for t in ('vo','medvo'):
            raw=get(t+i+'.xml','https://www.lamost.org/dr12/v0/'+t+'service/conesearch',{'RA':ra,'DEC':dec,'SR':.0014})
            assert 'TABLEDATA' in raw and '<TR>' not in raw
        eso=get('eso'+i+'.csv','https://archive.eso.org/tap_obs/sync',tap(f"select top 200 * from ivoa.obscore where s_ra between {ra-.003} and {ra+.003} and s_dec between {dec-.003} and {dec+.003}"))
        assert len(eso.strip().splitlines())==1 and 's_ra' in eso
        checks.append(dict(source_id=sid,DR20_APOGEE=rep[0],DR20_BOSS=rep[1],DR20_specObjAll=rep[2],LAMOST_DR12v0_LRS=0,LAMOST_DR12v0_MRS=0,ESO_centres=0))
    sid,ra,dec=stars['12']
    raw=get('rav12.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':'III/272/ravedr4,III/279/rave_dr5,III/283/ravedr6','-c':f'{ra:.7f} {dec:+.7f}','-c.rs':5,'-out.max':500,'-out.add':'_r','-out.all':1})
    for key,release,idcol in [('III/279/rave_dr5',5,'Name'),('III/283/ravedr6',6,'ObsID')]:
        data=raw.split('#Name: '+key)[1].split('#Name:')[0].splitlines()
        cols=next(r for r in data if r.startswith('_r')).split('\t')
        rows=[dict(zip(cols,r.split('\t'))) for r in data if r.startswith('0.55')]
        assert len(rows)==5
        for r in rows:visits.append(dict(source_id=sid,instrument='RAVE',release=release,epoch=r[idcol].strip(),v_kms=r['HRV'].strip(),s_kms=r['e_HRV'].strip()))
        vs=[float(r['HRV']) for r in rows]
        means.append(dict(instrument='RAVE',release=release,n=len(vs),mean=statistics.mean(vs),sd=statistics.stdev(vs)))
    assert [v['epoch'] for v in visits[-10:-5]]==[v['epoch'] for v in visits[-5:]]
    write('velocity_versions.csv',visits)
    write('velocity_means.csv',means)
    write('archive_counts.csv',checks)
if __name__=='__main__':check()
