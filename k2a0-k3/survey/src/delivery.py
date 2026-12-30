"""Gaia DR4 time series from ESA DataLink or the public AIP mirror. Cache completed responses."""
from urllib import request,parse,error
from xml.etree import ElementTree as ET
from pathlib import Path
import time, zipfile, os, re, json, hashlib,sys,shutil
ROOT=Path('raw')
USER_AGENT='GaiaDR4-K2A0-epoch-survey/1.0'

AIP='https://gaia.aip.de/'
ESA='https://gea.esac.esa.int/data-server/data'
def connect(url,params=None,timeout=300):
    payload=None if params is None else parse.urlencode(params).encode()
    return request.urlopen(request.Request(url,data=payload,headers={'User-Agent':USER_AGENT}),timeout=timeout)
def read(url,params=None,timeout=240):
    with connect(url,params,timeout) as r:return r.read()
class Return303(request.HTTPRedirectHandler):
    def http_error_303(self,req,fp,code,msg,headers):
        return fp
    http_error_302=http_error_303
def submit(url,params,dest):
    if dest.exists():return
    payload=parse.urlencode(dict(**params,PHASE='RUN')).encode()
    req=request.Request(url,data=payload,headers={'User-Agent':USER_AGENT})
    with request.build_opener(Return303).open(req,timeout=180) as r:
        if r.status in [302,303]:
            v=parse.urlparse(parse.urljoin(url,r.headers['Location']))
            assert v.hostname=='gaia.aip.de'
            jid=v.path.strip('/').split('/')[-1]
        else:
            jid=ET.fromstring(r.read()).findtext('{*}jobId')
        if not jid or not re.fullmatch('[a-zA-Z0-9-]+',jid):raise ValueError('invalid job')
        dest.write_text(jid)
        print('Public UWS receipt',r.status,dest.name,time.ctime())
def job(url,params,path):
    submit(url,params,path)
    url=url+'/'+path.read_text().strip()
    for j in range(180):
        time.sleep(6 if j<6 else 20)
        phase=read(url+'/phase').decode().strip()
        if j==0 or j%10==0:print(url.rsplit('/',2)[-2:],phase,flush=True)
        if phase=='COMPLETED':return url
        if phase in ['ERROR','ABORTED','ARCHIVED']:
            msg=read(url+'/error')[:400]
            path.rename(path.with_suffix('.failed'+str(int(time.time()))))
            raise RuntimeError(repr(msg))
    raise TimeoutError(url)
def transfer(url,params,path):
    tmp=path.with_suffix('.tmp')
    with connect(url,params,1200) as r,tmp.open('wb') as fp:
        shutil.copyfileobj(r,fp,1024**2)
    return tmp
def prepare(ids,path):
    assert 0<len(ids)<=1000
    # Use all-source IDs for the spectral checks and neighbouring sources.
    # Some stellar time series lack a row in the main DR4 source table.
    table='all_source_flags' if path.parent.name in ('velocity_angles','adjacent','volume_epoch','rvs_repeat','precision_epoch') else 'gaia_source'
    query='SELECT source_id FROM gaiadr4.'+table+' WHERE source_id IN ('+','.join(map(str,ids))+')'
    tap=job(AIP+'tap/async',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query,MAXREC=1000),path.with_suffix('.tap'))
    key=job(AIP+'uws/data-delivery',dict(job_id=tap.split('/')[-1],table_name='epoch_astrometry'),path.with_suffix('.delivery'))
    return key+'/results/result'
RESTART_PART=12*1024**2
def completed_file(url,path):
    # First use a single request. Only after interruption, fetch the remainder
    # of a large immutable file in bounded, sequential intervals. Requesting
    # exact intervals lets a server finish responses on unreliable links.
    while _completed_part(url,path) is False:time.sleep(1.5)
def _completed_part(url,path):
    # Save an incomplete body only with its remote identity. UWS result URLs
    # are immutable for a job. Never join two jobs or two declared lengths.
    tmp=path.with_suffix('.tmp')
    src=path.with_suffix('.transfer')
    ext=path.with_suffix('.extent')
    prev=src.read_text() if src.exists() else ''
    if prev!=url and tmp.exists():
        tmp.rename(path.with_suffix('.stale'+str(time.time_ns())))
    n=tmp.stat().st_size if tmp.exists() else 0
    total=etag=None
    if n and ext.exists():
        obj=json.loads(ext.read_text())
        if obj['url']==url:total,etag=obj['size'],obj['etag']
    if prev!=url:src.write_text(url)
    def complete():
        with tmp.open('rb') as fp:
            fp.seek(-min(1024,tmp.stat().st_size),2)
            return b'</VOTABLE>' in fp.read()
    if n and (total is None or total==n) and complete():
        tmp.replace(path);return
    # A complete but malformed body needs a fresh read.
    if total is not None and n>=total:n=0
    headers={'User-Agent':USER_AGENT}
    last=None
    if n:
        if path.parent.name in ('precision_epoch','rvs_repeat') and total and etag:
            last=min(total,n+RESTART_PART)-1
        headers['Range']='bytes=%d-'%n+('' if last is None else str(last))
        if etag:headers['If-Range']=etag
    req=request.Request(url,headers=headers)
    timeout=20 if path.parent.name=='precision_epoch' else 45 if path.parent.name in ('precision_epoch','rvs_repeat') else 150 if path.parent.name=='volume_epoch' else 420
    with request.urlopen(req,timeout=timeout) as r:
        size=r.headers.get('Content-Length')
        size=int(size) if size else None
        tag=r.headers.get('ETag')
        if tag and tag.startswith('W/'):tag=None
        if r.status==206:
            m=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers.get('Content-Range',''))
            if not m:raise ValueError('bad range')
            a,b,end=map(int,m.groups())
            if a!=n or not (a<=b<end) or size is not None and size!=b+1-a:
                raise ValueError('bad range')
            if (total is not None and total!=end) or (tag and etag and tag!=etag):
                raise ValueError('inconsistent result file')
            if last is not None and (last!=b or etag!=tag):raise ValueError('byte interval changed')
            total=end
            size=b+1-a
            tag=tag or etag
        elif r.status==200:n=0;total=size
        else:raise ValueError(str(r.status))
        with tmp.open('ab' if n else 'wb') as fp:
            meta=ext.with_suffix('.metadata')
            meta.write_text(json.dumps(dict(url=url,size=total,etag=tag)))
            meta.replace(ext)
            shutil.copyfileobj(r,fp,128*1024 if path.parent.name=='precision_epoch' else 1024**2)
        got=tmp.stat().st_size
        if r.status==206 and last is not None and got==last+1 and got<total:
            assert n<got
            return False
        if (size is not None and got!=n+size) or (total is not None and got!=total):
            raise IOError('incomplete AIP transfer')
    if not complete():raise ValueError('truncated VOTable')
    tmp.replace(path)
def aip(ids,path):
    completed_file(prepare(ids,path),path)
def esa(ids,path,product='EPOCH_ASTROMETRY',post=True):
    if not 1<=len(ids)<=50:
        raise ValueError('Anonymous ESA DataLink requests must contain 1 to 50 IDs')
    param=dict(ID=','.join(map(str,ids)),RELEASE='Gaia DR4',RETRIEVAL_TYPE=product,FORMAT='csv',DATA_STRUCTURE='DATAMODEL_GAIA',USE_ZIP_ALWAYS='true')
    url=ESA
    if not post:
        url+='?'+parse.urlencode(param)
        param=None
    tmp=transfer(url,param,path)
    if zipfile.is_zipfile(tmp):
        with zipfile.ZipFile(tmp) as z:
            print('files',len(z.namelist()),'first',z.namelist()[:2],flush=True)
            if not z.namelist() or z.testzip() is not None:raise ValueError('empty or damaged archive')
    else:
        with open(tmp,'rb') as f:raise ValueError(repr(f.read(300)))
    tmp.replace(path)
def fetch(mode,ids,folder):
    folder=Path(folder);folder.mkdir(exist_ok=True,parents=True)
    digest=hashlib.sha256(','.join(map(str,ids)).encode()).hexdigest()[:16]
    key=folder/(mode+'-'+digest)
    path=key.with_suffix('.vot' if mode=='aip' else '.zip')
    if not path.exists():
        key.with_suffix('.ids').write_text(''.join(str(i)+'\n' for i in ids))
        if mode=='aip':aip(ids,path)
        else:esa(ids,path,product='EPOCH_FLAGS_NSS' if mode=='flags' else 'EPOCH_ASTROMETRY',post=mode!='get')
    return path
if __name__=='__main__':
    mode=sys.argv[1]
    ids=list(map(int,Path(sys.argv[2]).read_text().split()))
    if len(sys.argv)>3: ids=ids[int(sys.argv[3]):]
    start=time.time()
    print('starting',mode,len(ids),time.ctime())
    try:
        path=fetch(mode,ids,ROOT/'epochs')
        print('success',path,path.stat().st_size,time.time()-start)
    except error.HTTPError as e:
        print(e.code,e.read(500))
        raise
