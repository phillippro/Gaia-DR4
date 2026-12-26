"""Optional NADC row-group extraction. Python with PyArrow, no full catalogue needed."""
from pathlib import Path
import csv,io,json,sys,hashlib,struct,urllib.request
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

HERE=Path(__file__).resolve().parent
URL='https://casdc.china-vo.org/mirror/Gaia/dr4/Golden_sample/EpochAstrometryGoldenSample/data/region=410/sector_001/EpochAstrometryGoldenSample_410_001_001.parquet'
N=307016745
SID=2452378776434477184
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def get(a,b,dest):
    req=urllib.request.Request(URL,headers={'Range':f'bytes={a}-{b-1}'})
    with urllib.request.urlopen(req,timeout=900) as r:
        assert r.status==206 and r.headers['Content-Range']==f'bytes {a}-{b-1}/{N}'
        with dest.open('wb') as out:
            while True:
                piece=r.read(1024*1024)
                if not piece:break
                out.write(piece)
    assert dest.stat().st_size==b-a

class Segments(io.RawIOBase):
    """Serve ranges already retrieved from the Parquet file. Gaps are errors."""
    def __init__(self,footer,segment,lo,hi):
        self.footer,self.f,self.lo,self.hi,self.pos=footer,segment,lo,hi,0
    def seekable(self):return True
    def readable(self):return True
    def tell(self):return self.pos
    def seek(self,n,whence=0):
        self.pos=[0,self.pos,N][whence]+n
        return self.pos
    def read(self,n=-1):
        lo=self.pos
        hi=min(N,lo+n) if n>=0 else N
        if lo>=N:return b''
        if lo>=N-len(self.footer): data=self.footer[lo-(N-len(self.footer)):hi-(N-len(self.footer))]
        elif self.lo<=lo<=hi<=self.hi:
            self.f.seek(lo-self.lo)
            data=self.f.read(hi-lo)
        elif 0<=lo<=hi<=4:data=b'PAR1'[lo:hi]
        else:raise ValueError((lo,hi))
        self.pos=hi
        assert len(data)==hi-lo
        return data

def text(v):
    if isinstance(v,list):return '('+', '.join('null' if z is None else text(z) for z in v)+')'
    if v is None:return ''
    if isinstance(v,bool):return str(v).lower()
    return str(v)

def main(path,refresh=False):
    f=HERE/'footer.bin'
    if refresh:get(N-65536,N,f)
    ft=f.read_bytes()
    assert ft[-4:]==b'PAR1' and struct.unpack('<I',ft[-8:-4])[0]<len(ft)-8
    m=pq.read_metadata(pa.BufferReader(ft))
    groups=[]
    for j in range(m.num_row_groups):
        stat=m.row_group(j).column(1).statistics
        if stat.min<=SID<=stat.max:groups.append(j)
    [j]=groups
    g=m.row_group(j)
    bounds=[]
    for k in range(g.num_columns):
        c=g.column(k)
        start=c.dictionary_page_offset if c.has_dictionary_page else c.data_page_offset
        bounds.append((start,start+c.total_compressed_size))
    lo,hi=min(a for a,b in bounds),max(b for a,b in bounds)
    assert (lo,hi)==(131490283,263075257)
    if refresh:get(lo,hi,path)
    assert path.stat().st_size==hi-lo
    with path.open('rb') as stream:
        data=pq.ParquetFile(Segments(ft,stream,lo,hi),pre_buffer=False)
        rows=[]
        for batch in data.iter_batches(row_groups=[j],batch_size=4096,use_threads=False):
            keep=pc.equal(batch.column(1),pa.scalar(SID))
            if pc.any(keep).as_py():rows.extend(batch.filter(keep).to_pylist())
    assert rows and len({r['transit_id'] for r in rows})==len(rows)
    with (HERE/'nadc_tau.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(rows[0].keys())
        for r in sorted(rows,key=lambda x:x['transit_id']):w.writerow([text(v) for v in r.values()])
    evidence=dict(url=URL,archive='https://nadc.china-vo.org/res/r103471/',full_bytes=N,source_id=str(SID),
                  row_group=j,group_rows=g.num_rows,n_transits=len(rows),range_inclusive=[lo,hi-1],
                  rowgroup_sha256=sha(path),footer_sha256=sha(f),csv_sha256=sha(HERE/'nadc_tau.csv'),
                  types={field.name:str(field.type) for field in data.schema_arrow})
    out=HERE/'archive.json'
    if out.exists():assert json.loads(out.read_text())==evidence
    else:out.write_text(json.dumps(evidence,indent=2)+'\n')
    print(len(rows),'NADC transits in row group',j,'columns',len(rows[0]))
if __name__=='__main__':
    main(Path(sys.argv[1]),'--fetch' in sys.argv)
