"""Read a full WFC3/UVIS FLC from a stream with a bounded local footprint.
Only the primary header, distortion tables and regions surrounding the pair
are read by the science code. Compute original checksums before discarding
any bytes. Zero holes in the private sparse temporary are never measured.
"""
from cut import *
import tempfile,re,signal,os
def convert(stream,name,base,verify=False):
    assert re.fullmatch('[a-z0-9]{8}q',name),name
    hh=hashlib.sha256();sums=[];boxes={};kept={};num=0;total=0
    def pull(k):
        v=stream.read(k)
        hh.update(v)
        if v and len(v)!=k:raise IOError('short block')
        return v
    def checksum(b):return int(np.frombuffer(b,dtype='>u4').sum(dtype=np.uint64))
    def squash(s):
        while s>0xffffffff:s=(s&0xffffffff)+(s>>32)
        return s
    with tempfile.TemporaryDirectory(dir=base,prefix='fstamp-') as d:
        p=Path(d)/(name+'_flc.fits')
        with open(p,'xb') as f:
            while True:
                block=pull(2880)
                if not block:break
                assert block[:8] in [b'SIMPLE  ',b'XTENSION'],block[:24]
                head=b''
                while True:
                    head+=block
                    if any(block[k:k+8]==b'END     ' for k in range(0,2880,80)):break
                    assert len(head)<1<<20
                    block=pull(2880);assert block
                h=fits.Header.fromstring(head,sep='')
                f.write(head)
                count=h.data_size_padded
                assert 0<=count<64*1024**2
                if not num:
                    assert h['ROOTNAME'].lower()==name and h['FILTER']==BAND and count==0
                    t=Time((h['EXPSTART']+h['EXPEND'])/2,format='mjd').jyear-2017.5
                    pos=[162.30569-2.77*t/2150.,-53.31767+.35*t/3600.]
                num+=1
                x=h.get('EXTNAME','');live=x in ('SCI','ERR','DQ')
                if live:
                    ext=h['EXTVER'];nx,ny=h['NAXIS1'],h['NAXIS2'];b=abs(h['BITPIX'])//8
                    assert nx*ny*b==h.data_size
                    if x=='SCI':
                        # Rough tangent-plane prediction. The measurement itself
                        # uses the full distortion lookup tables in cut.py.
                        w=WCS(naxis=2);w.wcs.crpix=[h['CRPIX1'],h['CRPIX2']]
                        w.wcs.crval=[h['CRVAL1'],h['CRVAL2']]
                        w.wcs.cd=np.array([[h['CD1_1'],h['CD1_2']],[h['CD2_1'],h['CD2_2']]])
                        w.wcs.ctype=['RA---TAN','DEC--TAN']
                        i,j=np.rint(w.all_world2pix([pos],0)[0]).astype(int)
                        x0,y0,x1,y1=np.clip([i-370,j-370,i+371,j+371],[0,0,0,0],[nx,ny,nx,ny])
                        boxes[ext]=tuple(map(int,[x0,y0,x1,y1]))
                    x0,y0,x1,y1=boxes[ext]
                    assert 0<=x0<=x1<=nx and 0<=y0<=y1<=ny
                    kept[(x,ext)]=1
                else:assert count<5*1024**2
                start=f.tell();data=0;res=count
                if live:
                    rowlen=nx*b
                    for y in range(0,ny,64):
                        ys=min(64,ny-y);v=pull(rowlen*ys);assert v
                        data+=checksum(v);res-=len(v)
                        if y+ys>y0 and y<y1 and x0<x1:
                            for l in range(max(y,y0),min(y+ys,y1)):
                                f.seek(start+rowlen*l+x0*b)
                                f.write(v[(l-y)*rowlen+x0*b:(l-y)*rowlen+x1*b])
                if res:
                    v=pull(res);assert v;data+=checksum(v)
                    if not live:f.write(v)
                if 'DATASUM' in h:
                    assert squash(data)==int(h['DATASUM']),(x,squash(data),h['DATASUM'])
                if 'CHECKSUM' in h:
                    assert squash(data+checksum(head))==0xffffffff,(x,h['CHECKSUM'])
                    sums.append(x)
                total+=len(head)+count
                assert total<220*1024**2
                f.seek(start+count);f.truncate()
                assert f.tell()==total
        assert len(boxes)==2 and len(kept)==6 and total>140*1024**2 and num>=7
        print('full bytes',total,'temporary',p.stat().st_blocks*512,'checksums',len(sums),'sha256',hh.hexdigest(),flush=True)
        cut(p,hh.hexdigest(),boxes,verify)
if __name__=='__main__':
    signal.alarm(2100)
    fifo=Path(sys.argv[1])
    assert fifo.is_fifo()
    with fifo.open('rb') as s:convert(s,sys.argv[2],fifo.parent,'--verify' in sys.argv)
    fifo.unlink()
