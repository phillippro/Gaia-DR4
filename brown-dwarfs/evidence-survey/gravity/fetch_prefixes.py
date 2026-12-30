"""Optional archive replay. Read the sizes and SHA-256 digests frozen in prefixes.csv."""
from pathlib import Path
import os, csv, hashlib, re, sys, subprocess
here=Path(__file__).resolve().parent
root=Path(os.environ.get('BD_OIFITS',here/'archive'))
def good(f,r):
    return f.is_file() and f.stat().st_size==int(r['bytes']) and hashlib.sha256(f.read_bytes()).hexdigest()==r['sha256']
def run(fetch=False):
    root.mkdir(parents=True,exist_ok=True)
    with (here/'prefixes.csv').open() as f:entries=list(csv.DictReader(f))
    for row in entries:
        p=root/(str(int(row['id']))+'.fits')
        if good(p,row):continue
        name=row['product']
        assert re.fullmatch('ADP[0-9T.:-]+',name)
        if not fetch:raise ValueError('Missing or changed archive data in '+str(p))
        if p.exists():raise ValueError('Mismatched file already exists at '+str(p))
        temp=p.with_suffix('.part')
        print(name,flush=True)
        subprocess.run(['curl','-fsSL','--range','0-'+str(int(row['bytes'])-1),'--retry','4',
                        'https://dataportal.eso.org/dataPortal/file/'+name,'-o',str(temp)],check=True)
        if not good(temp,row):raise ValueError('Check failed for '+name)
        temp.rename(p)
    print('Verified',len(entries),'ESO archive prefixes')
if __name__=='__main__':run('--fetch' in sys.argv)
