"""Verify TAP masses in one complete pilot shard against Flatiron ApXp Parquet metadata."""
from pathlib import Path
import csv,json,hashlib,urllib.request,math,argparse
import numpy as np
import pyarrow.parquet as pq
D=Path(__file__).resolve().parent
BASE='https://users.flatironinstitute.org/~gaia/dr4/Astrophysical_parameters/ApXp/'
def verify(folder,download):
    mf=D/'ap_md5.txt'
    path=D/'ApXp_801032_001_001.parquet'
    if download and not mf.exists():mf.write_bytes(urllib.request.urlopen(BASE+'_MD5SUM.txt',timeout=120).read())
    digest,rel=next(s.split() for s in mf.read_text().splitlines() if s.endswith(path.name))
    if download and not path.exists():path.write_bytes(urllib.request.urlopen(BASE+rel[2:],timeout=160).read())
    assert hashlib.file_digest(path.open('rb'),'md5').hexdigest()==digest
    keys=['mass_flame','mass_flame_lower','mass_flame_upper','flags_flame','evolstage_flame']
    sids=[r['source_id'] for r in csv.DictReader((folder/'selection.csv').open()) if r['region']=='801032']
    raw=pq.read_table(path,columns=['source_id']+keys,filters=[('source_id','in',list(map(int,sids)))])
    tab={str(r['source_id']):r for r in raw.to_pylist()}
    prior={r['source_id']:r for r in csv.DictReader((D/'flame.csv').open()) if r['source_id'] in set(sids) and r['tap_status']=='ap_xp'}
    assert set(tab)==set(prior) and len(tab)==raw.num_rows
    diffs=[];nmass=0
    for sid,r in prior.items():
        for key in keys:
            x=tab[sid][key];y=r[key]
            if (x is None or (isinstance(x,float) and not math.isfinite(x))) and not y:continue
            if key=='flags_flame':
                assert str(x)==y;continue
            assert np.float32(x)==np.float32(y),(sid,key,x,y)
            if key=='mass_flame':nmass+=1;diffs.append(abs(float(x)-float(y)))
    return dict(flatiron_url=BASE+rel[2:],md5=digest,source_count=len(sids),ap_xp_count=len(tab),finite_mass_count=nmass,max_abs_mass_msun=max(diffs),float32_equal=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('folder',type=Path);p.add_argument('--download',action='store_true')
    a=p.parse_args();result=verify(a.folder,a.download)
    (D/'pilot_check.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
