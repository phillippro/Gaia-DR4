"""Retrieve FoV epoch photometry from Gaia@AIP via TAP and UWS Data Delivery.
Usage: python download_aip.py INPUT_ID_FILE OUTPUT_PREFIX
See https://gaia.aip.de/cms/services/data-delivery-service
"""
from pathlib import Path
from xml.etree import ElementTree as ET
import sys, time, os
import requests
def run(ids,prefix):
    if not 0<len(ids)<=1000 or any(not str(k).isdigit() for k in ids): raise ValueError('Expect 1–1000 numeric IDs')
    ids=sorted(set(map(str,ids)),key=int)
    manifest=Path(f'{prefix}_requested.txt')
    if manifest.exists() and manifest.read_text().split()!=ids:
        raise ValueError('Choose a fresh output prefix for a different source list.')
    manifest.write_text(chr(10).join(ids)+chr(10))
    session=requests.Session()
    if os.getenv('AIP_TOKEN'): session.headers['Authorization']='Token '+os.environ['AIP_TOKEN']
    def post(url,**kw):
        r=session.post(url,data=kw,timeout=130)
        r.raise_for_status()
        return r
    def submit(endpoint,stage,**kw):
        record=Path(f'{prefix}_{stage}.url')
        if record.exists():
            url=record.read_text().strip()
            if not url.startswith(f'https://gaia.aip.de/{endpoint}/'): raise ValueError('Invalid job URL')
        else:
            r=post('https://gaia.aip.de/'+endpoint,**kw)
            job=ET.fromstring(r.content).findtext('{*}jobId')
            if not job: raise RuntimeError(r.text[:500])
            url=f'https://gaia.aip.de/{endpoint}/{job}'
            record.write_text(url)
            print(url,flush=True)
            post(url+'/phase',PHASE='RUN')
        for i in range(170):
            try:
                res=session.get(url+'/phase',timeout=80)
                res.raise_for_status()
                phase=res.text.strip()
            except requests.RequestException as exc:
                print(str(exc)[:120],flush=True)
                time.sleep(12)
                continue
            print(stage,phase,flush=True)
            if phase=='COMPLETED':return url
            if phase=='PENDING':post(url+'/phase',PHASE='RUN')
            if phase in ('ERROR','ABORTED'):raise RuntimeError(session.get(url+'/error',timeout=60).text[:500])
            time.sleep(min(14,3+i))
        raise TimeoutError('Run again with the same prefix to resume.')
    query='SELECT source_id FROM gaiadr4.gaia_source WHERE source_id IN ('+','.join(ids)+')'
    tap=submit('tap/async','tap',REQUEST='doQuery',LANG='ADQL',QUERY=query)
    url=submit('uws/data-delivery','epoch',job_id=tap.split('/')[-1],table_name='epoch_photometry')
    result=session.get(url+'/results/result',timeout=240)
    result.raise_for_status()
    print(len(result.content),result.content[:110],flush=True)
    if b'<VOTABLE' not in result.content[:1024] or b'value="ERROR"' in result.content[:4096]:
        raise ValueError(f'Unexpected Gaia@AIP result {result.content[:500]!r}')
    Path(f'{prefix}_result.dat').write_bytes(result.content)
if __name__=='__main__':
    run(Path(sys.argv[1]).read_text().split(),sys.argv[2])
