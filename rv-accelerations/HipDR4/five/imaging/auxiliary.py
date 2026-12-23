"""Extra data availability probes, independent of the five-target TAP search."""
import csv, io, hashlib, sys
from pathlib import Path
from search import KOA, fetch, write

def main(cache):
    cache.mkdir(exist_ok=True,parents=True)
    rows=[]
    q="select koaid,description,filetype,ingesttype from koa_reduced_data where koaid like 'OS.20080515.%'"
    gem='https://archive.gemini.edu/jsonsummary/ra=191.641875/dec=11.378495/sr=120'
    for archive,url,key,params in [
        ('Gemini_direct',gem,'gemini_auth',None),
        ('OSIRIS_reduced',KOA,'exomat',{'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q})]:
        rec=dict(hip=62350,archive=archive,url=url,adql=q if params else '',status='unknown',n_records='',sha256='')
        try:
            raw=fetch(url,params,key,cache)
            rec['sha256']=hashlib.sha256(raw).hexdigest()
            if archive=='Gemini_direct':
                import json
                result=json.loads(raw)
                assert isinstance(result,list)
                rec.update(status='OK',n_records=len(result))
            else:
                table=csv.DictReader(io.StringIO(raw.decode('utf-8-sig')))
                assert 'koaid' in table.fieldnames
                rec.update(status='OK',n_records=len(list(table)))
        except Exception as exc:
            response=getattr(exc,'response',None)
            rec['status']='ERROR '+type(exc).__name__
            if response is not None:
                rec['status']+=' '+str(response.status_code)
                if 'login required' in response.text.lower():rec['status']+=' login required'
        print(rec,flush=True)
        rows.append(rec)
    write('auxiliary.csv',rows)
if __name__=='__main__':main(Path(sys.argv[1] if len(sys.argv)>1 else 'cache'))
