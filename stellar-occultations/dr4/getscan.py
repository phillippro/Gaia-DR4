from pathlib import Path
import hashlib,requests,concurrent.futures,pyarrow.parquet as pq,os, time
base="https://cdn.gea.esac.esa.int/Gaia/gdr4/Auxiliary/CommandedScanLaw/"
def fetch(i):
 md,rel=i.split()
 target=Path('scan'+rel.split('rev')[-1][:2]+'.parquet')
 if target.exists(): return
 f=target.with_suffix('.tmp')
 for retry in range(3):
  try:
   with requests.get(base+rel[2:],stream=True,timeout=100) as r:
    r.raise_for_status()
    digest=hashlib.md5()
    with f.open('wb') as fp:
     for b in r.iter_content(1<<20):fp.write(b);digest.update(b)
    if digest.hexdigest()!=md: raise IOError((md,digest.hexdigest()))
   p=pq.ParquetFile(f);print(p.schema.names,p.metadata.num_rows,flush=True)
   pq.write_table(p.read(columns=['jd_time','ra_fov1','dec_fov1','ra_fov2','dec_fov2']),target,compression='zstd')
   f.unlink();print(target,flush=True);return
  except Exception as e:print(e,flush=True); time.sleep(3)
 raise IOError(rel)
if __name__=='__main__':
 ls=requests.get(base+'_MD5SUM.txt',timeout=35).text.strip().splitlines()
 Path('scan.md5').write_text('\n'.join(ls))
 with concurrent.futures.ThreadPoolExecutor(2) as pool:list(pool.map(fetch,ls))
