"""Reproduce an ESO CalSelector inventory without downloading the multi-GB exposures.
Call with --metadata to refresh missing associations. No passwords or cookies are used.
"""
import xml.etree.ElementTree as ET
import csv,sys,hashlib,subprocess
from pathlib import Path
from collections import defaultdict
D=Path(__file__).resolve().parent
folder=D/'associations';folder.mkdir(exist_ok=True)
def save(name,rows):
    with (D/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for a in rows for k in a)))
        w.writeheader();w.writerows(rows)
def parse(p):
    r=ET.parse(p)
    names=[a.attrib['name'] for a in r.findall('.//{*}FIELD')]
    return [dict(zip(names,[v.text or '' for v in a])) for a in r.findall('.//{*}TR')]
def association(key):
    url='https://archive.eso.org/calselector/v1/associations?dp_id='+key+'&mode=Raw2Master&responseformat=votable'
    p=folder/(key+'.xml')
    if not p.is_file() and '--metadata' in sys.argv:
        tmp=p.with_suffix('.part')
        try:
            subprocess.run(['curl','-fsSL','--connect-timeout','15','--max-time','80','--retry','1',url,'-o',str(tmp)],check=True)
            data=parse(tmp)
            if any(r.get('semantics')=='#this' for r in data):tmp.replace(p)
        except (subprocess.SubprocessError,ET.ParseError):pass
        print(key,p.exists(),flush=True)
    return (parse(p) if p.is_file() else []),url
def main():
    rows=[];deps=[];master={};counts=defaultdict(int)
    for a in csv.DictReader((D/'raw4747.csv').open()):
        if a['target']!='HD 4747':continue
        key=a['dp_id'];data,url=association(key)
        obj=next((r for r in data if r['semantics']=='#this'),{})
        assert not obj or obj['ID'].split('?')[-1]==key
        night=int(float(a['mjd_obs']));role='sky' if 'SKY' in a['dp_type'] else ('off_axis' if float(a['exposure'])>300 else 'on_axis')
        rows.append(dict(night=night,raw=key,role=role,block=a['ob_id'],date_release=a['release_date'],exposure=a['exposure'],
                         category=obj.get('eso_category'),bytes=obj.get('content_length'),details=obj.get('description'),selector=url,
                         access=obj.get('access_url','https://dataportal.eso.org/dataPortal/file/'+key)))
        for b in data:
            if b.get('semantics')!='#calibration':continue
            id0=b['access_url'].rsplit('/',1)[1]
            v=dict(product=id0,category=b['eso_category'],bytes=b['content_length'],access=b['access_url'])
            assert master.setdefault(id0,v)==v
            counts[id0]+=1
            deps.append(dict(raw=key,night=night,**v))
    assert len(rows)==len({r['raw'] for r in rows})==44
    unique=[dict(**v,uses=counts[k]) for k,v in sorted(master.items())]
    save('science4747',rows);save('calibrations4747',unique);save('dependencies4747',deps)
    print(len(rows),'raw,',sum(bool(r.get('bytes')) for r in rows),'with bytes,',len(master),'master calibrations,',len(deps),'links')
    for name,data in [('Raw',rows),('Master',unique)]:print(name,sum(int(r.get('bytes') or 0) for r in data),'bytes')
if __name__=='__main__':main()

