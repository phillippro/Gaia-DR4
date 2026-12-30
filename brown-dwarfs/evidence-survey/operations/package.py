"""Create the portable research archive from curated local files only.
Run from the complete project tree. No external access or Slurm needed.
"""
from pathlib import Path
from collections import Counter
import argparse,csv,os,hashlib,re,zipfile
from verify import D,documents,sha
BASE=D.parent
DEFAULT=D/'BD-exomoon-20261230.zip'
def supporting_files():
    """Include the reviewed subprojects and their exact survey inputs."""
    def checked(folder,name,digest):
        p=folder/name
        assert folder in p.parents and p==p.resolve() and p.is_file(),name
        assert sha(p)==digest,p
        return p
    for index in (BASE/'host-test-gaia/MANIFEST.sha256',
                  D/'population/MANIFEST.sha256',D/'observing-proposals/SHA256SUMS'):
        yield index
        for line in index.read_text().splitlines():
            digest,name=line.split('  ',1)
            yield checked(index.parent,name,digest)
    for table,field in [('population/input/provenance.csv','file'),
                        ('observing-proposals/input/sources.csv','parent')]:
        with (D/table).open(newline='',encoding='utf-8') as stream:
            for item in csv.DictReader(stream):
                yield checked(D,item[field],item['sha256'])
    for table in ('aliases gaia nss_acceleration_astro nss_masses nss_two_body_orbit '
                  'nss_multiple_orbits nss_resolved_pair rotation_modulation spurious extended_xp').split():
        for group in ('extended','cold'):
            yield D/group/'data'/(table+'.adql')
def entries():
    required=documents()
    confirmed={p for p in required if p.is_file()}
    assert all(p.exists() for p in required)
    assert {p.relative_to(BASE).as_posix()for p in required if D not in p.parents}=={
        'companion-data/REPORT.md','companion-data/results/india_transits.csv',
        'host-test-gaia/METHODS.md','target-selection/additional_targets.csv'}
    def add(*patterns):
        for pattern in patterns:
            confirmed.update(p for p in D.glob(pattern)if p.is_file())
    add('*.md','REPORT.html','REPORT.pdf','*/*.py','*/*.cpp','*/*.h','*/*.sh',
        'spectral/astro/*.py','spectral/nods/*.py','render/*.js','render/*.html','render/*.css','render/*.md',
        'results/*.csv','inputs/*.npz','inputs/*.csv','inputs/*.adql',
        'validation/*.csv','validation/*.npz','validation/*.txt',
        'tables/sum/*.csv','tables/hostlimits/*.csv','tables/hostlimits/linear_*.npz',
        'tables/hostlimits/direct_data.npz','tables/hostlimits/rv_run_*.npz','tables/added_summary_42581.csv',
        'logs/modules.txt','logs/requirements.txt','operations/*.csv','operations/accounting.psv',
        'operations/*.adql','operations/eso_kit.sha256',
        'provenance/*.csv','provenance/*.json','provenance/gaia/*','provenance/catalogue/*',
        'cold/data/surveys/*.csv','cold/data/surveys/*.adql','cold/data/surveys/*.tsv',
        'indi/*.csv','hirise/profile.npz','hirise/sepB_info.csv','spectral/basis/spline_nights.csv',
        'spectral/design_dates.csv','spectral/profiles/mutual/fits/compared.csv','spectral/profiles/risk/*.csv','spectral/profiles/sum/*.csv',
        'spectral/profiles/precision/*.csv','spectral/profiles/predictive_linear.csv','spectral/sum_frame.csv')
    confirmed.update(supporting_files())
    for r in required:
        if r.is_dir():assert any(r in p.parents for p in confirmed),r
    files={}
    for f in sorted(confirmed):
        assert f==f.resolve() and BASE in f.parents,f
        name=f.relative_to(BASE).as_posix()
        assert not any(k.startswith('.')for k in Path(name).parts),name
        assert f.suffix.lower()not in ('.dylib','.so','.pyc','.log','.tmp','.pkl','.pickle','.shh','.zip'),name
        assert '\n' not in name and '\r'not in name and name not in files
        files[name]=f
    assert len({k.casefold()for k in files})==len(files)
    return files
def archive(target):
    files=entries()
    size=sum(f.stat().st_size for f in files.values())
    print(len(files),'members before manifest',size,'uncompressed bytes',flush=True)
    print(Counter(f.suffix for f in files.values()),flush=True)
    if target is None:return
    assert target.suffix=='.zip'
    tmp=target.with_suffix('.partial')
    manifest=[]
    def put(z,name,data):
        row=zipfile.ZipInfo(name,(2026,12,30,0,0,0))
        row.create_system=3
        row.external_attr=(0o100755 if name.endswith('.sh') else 0o100644)<<16
        z.writestr(row,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=4)
    with zipfile.ZipFile(tmp,'w',allowZip64=True)as z:
        for name,f in files.items():
            b=f.read_bytes()
            if f.suffix in ['.py','.sh','.html','.md','.json','.js','.cpp','.txt','.h']:
                assert not re.search(rb'(?:-----BEGIN [A-Z ]*PRIVATE KEY-----|ghp_[a-zA-Z0-9]{20,}|github_pat_\w{30,}|Authorization: Bearer [A-Za-z0-9_]{12,})',b),name
            put(z,name,b)
            manifest.append(hashlib.sha256(b).hexdigest()+'  '+name+'\n')
        put(z,'MANIFEST.sha256',''.join(manifest).encode())
    with zipfile.ZipFile(tmp,'r')as z:
        assert sorted(z.namelist())==sorted([*files,'MANIFEST.sha256'])
        assert z.testzip()is None
    tmp.replace(target)
    target.with_suffix('.zip.sha256').write_text(sha(target)+'  '+target.name+'\n')
    print(target.name,target.stat().st_size,'bytes, member CRCs verified')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--list',action='store_true');p.add_argument('--out',type=Path,default=DEFAULT)
    q=p.parse_args()
    archive(None if q.list else q.out)
