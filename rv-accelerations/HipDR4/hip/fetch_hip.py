from pathlib import Path
import time,requests,os,hashlib,zipfile
url="https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true"
sha256='db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59'
def run():
    of=Path('ResRec_JavaTool_2014.zip')
    if of.exists():
        digest=hashlib.sha256()
        with of.open("rb") as fp:
            for chunk in iter(lambda: fp.read(1048576), b""):digest.update(chunk)
        if digest.hexdigest()!=sha256:raise ValueError("Unexpected Hipparcos-2 zip checksum")
        return
    for attempt in range(5):
        try:
            with requests.get(url,stream=True,timeout=150) as r:
                print(r.status_code,r.headers.get('Content-Length'),flush=True)
                r.raise_for_status()
                digest=hashlib.sha256()
                with open('raw.part','wb') as fp:
                    for j,chunk in enumerate(r.iter_content(chunk_size=1048576)):
                        fp.write(chunk);digest.update(chunk)
                        if j%50==0:print(j+1,time.ctime(),flush=True)
                if not zipfile.is_zipfile('raw.part') or digest.hexdigest()!=sha256:raise ValueError('Unexpected Hipparcos-2 download')
                Path('zip.sha256').write_text(digest.hexdigest()+'  '+of.name+'\n')
                os.replace('raw.part',of)
                return
        except Exception as ex:print(ex,flush=True);time.sleep(2)
    raise RuntimeError('download failed')
if __name__=='__main__':run()
