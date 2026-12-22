"""Resume a byte-ranged v2.4 download from the public Caltech Box release."""
from pathlib import Path
import concurrent.futures as cp, hashlib, time, os, requests, threading, sys, random
url='https://caltech.app.box.com/index.php?rm=box_download_shared_file&shared_name=m90be6hpsjypknrwswkfvw2npiqfotc3&file_id=f_2663043674393'
size=5214430080
sha='c57891ee4b803721f54d1a0fa8320c663c01aaa30d0c72f3e0c9ec40a1b8ade8'
def main():
    target=Path(sys.argv[1] if len(sys.argv)>1 else 'OpenOrbit_v2.4.fits')
    block=16*1024*1024
    partial=target.with_suffix('.fits.part')
    log=target.with_suffix('.fits.progress')
    if not target.exists():
        if not partial.exists(): log.write_text('')
        fd=os.open(partial,os.O_RDWR|os.O_CREAT,0o644)
        os.ftruncate(fd,size)
        seen=set(int(x) for x in log.read_text().split() if x.strip()) if log.exists() else set()
        lock=threading.Lock()
        def getlink():
            with requests.get(url,headers={'Range':'bytes=0-63'},timeout=80,stream=True) as r:
                r.raise_for_status()
                assert r.status_code==206
                return r.url
        link=[getlink()]
        start=time.time()
        print('Starting',len(seen),'blocks completed',flush=True)
        def fetch(i):
            if i in seen: return
            l=i*block; h=min(size,l+block)-1
            for k in range(8):
                try:
                    with requests.get(link[0],headers={'Range':f'bytes={l}-{h}','Accept-Encoding':'identity'},stream=True,timeout=110) as r:
                        if r.status_code in [401,403,404]:
                            link[0]=getlink()
                            raise RuntimeError('renewing link')
                        if r.status_code!=206 or r.headers.get('Content-Range')!=f'bytes {l}-{h}/{size}':
                            raise RuntimeError((r.status_code,r.headers.get('Content-Range')))
                        b=r.content
                        if len(b)!=h-l+1: raise RuntimeError('partial')
                        if os.pwrite(fd,b,l)!=len(b): raise RuntimeError('short write')
                    with lock:
                        with log.open('a') as f: print(i,file=f)
                        seen.add(i)
                        if len(seen)<10 or len(seen)%10==0: print(len(seen),i,round(time.time()-start,1),flush=True)
                    return
                except Exception as e:
                    print('retry',i,k,type(e).__name__, str(e)[:48].split('https')[0],flush=True)
                    time.sleep(min(20,1.65**k)+random.random())
            raise RuntimeError(i)
        with cp.ThreadPoolExecutor(int(os.environ.get('OO_WORKERS','8'))) as pool: list(pool.map(fetch,range((size+block-1)//block)))
        os.fsync(fd);os.close(fd)
    path=target if target.exists() else partial
    with path.open('rb') as f: digest=hashlib.file_digest(f,'sha256').hexdigest()
    print(digest)
    if digest!=sha: raise ValueError('SHA256 mismatch')
    if path!=target: partial.rename(target)
if __name__=='__main__':main()
