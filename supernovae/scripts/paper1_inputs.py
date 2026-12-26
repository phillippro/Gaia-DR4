"""Acquire the three published optical tables and independent DR4 DataLink files."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / 'intermediate'
RAW = CACHE / 'raw'
XP = CACHE / 'xp'
GROUND = ROOT / 'data/ground'
SID = {'ASASSN-15lh': 6408878249799922304, 'SN2017hcc': 2421760195100133632,
       'SN2015da': 1496996424227576192}
SOURCES = {
    'raw/dong.pdf': 'https://arxiv.org/pdf/1507.03010',
    'raw/moran.pdf': 'https://backend.orbit.dtu.dk/ws/portalfiles/portal/303299708/aa44565_22.pdf',
    'raw/tartaglia.tsv': 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2bA/635/A39&-out.max=unlimited',
    'raw/gaia-dr4-gaiaxpy.zip': 'https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-gaiaxpy.zip',
}
for sid in SID.values():
    for kind, suffix in [('EPOCH_SPECTRUM_XP', ''), ('EPOCH_PHOTOMETRY', '_phot')]:
        SOURCES[f'xp/{sid}{suffix}.xml'] = (
            f'https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{sid}&RETRIEVAL_TYPE={kind}'
            '&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable&VALID_DATA=false&RELEASE=Gaia+DR4')


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def download():
    for rel, url in SOURCES.items():
        path = CACHE / rel
        if path.exists() or (rel.endswith('.zip') and (CACHE/'calibrations.h5').exists()):
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(path.suffix+'.part')
        subprocess.run(['curl', '-fsSL', '--retry', '3', '-o', str(tmp), url], check=True)
        tmp.replace(path)
    import zipfile
    import shutil
    dest = CACHE / 'calibrations.h5'
    if not dest.exists():
        with zipfile.ZipFile(RAW / 'gaia-dr4-gaiaxpy.zip') as z:
            member, = [n for n in z.namelist() if n.endswith('.h5')]
            tmp = dest.with_suffix('.part')
            with z.open(member) as data, tmp.open('wb') as out:
                shutil.copyfileobj(data, out)
            tmp.replace(dest)


def table(name):
    return subprocess.check_output(['pdftotext','-layout',str(RAW / (name+'.pdf')),'-'], text=True)


def dong():
    block = table('dong').split('Table S4: ASAS-SN')[1].split('Table S5:')[0]
    for line in block.splitlines():
        if re.match(r'\s*57\d{3}\.',line):
            mjd, mag, err = line.replace('>','').split()
            yield mjd, 'V', mag, '' if err == '-' else err, '>' in line, 'ASAS-SN', 'Dong+2016 S4'


def moran():
    block = table('moran').split('Table A.1. Optical')[1].split('Table A.2. Swift')[0]
    for line in block.splitlines():
        if not re.match(r'\s*20\d\d-',line):
            continue
        date, mjd, phase, rest = line.split(maxsplit=3)
        for band in 'BVgriz':
            cell = re.match(r'(-|([0-9.]+)\s*\(([0-9.]+)\)|>\s*([0-9.]+))\s*',rest)
            if cell is None:
                raise ValueError(line)
            rest=rest[cell.end():]
            if cell[1]!='-':
                yield mjd,band,cell[2] or cell[4],cell[3] or '',bool(cell[4]),date,'Moran+2023 A1'
        if re.match(r'[-0-9]',rest):
            raise ValueError(line)
        yield date, rest


def tartaglia():
    for idx,block in enumerate((RAW/'tartaglia.tsv').read_text().split('#Table')[1:3],1):
        lines = [s for s in block.splitlines() if s and (s.startswith('Date') or re.match(r'^20\d{6}',s))]
        for row in csv.DictReader(lines,delimiter='\t'):
            for band in ('UBVRI' if idx==1 else 'ugriz'):
                col=band+'mag'
                if row[col].strip():
                    flag=row.get('l_'+col,'').strip()
                    assert flag in ('','>')
                    yield row['MJD'],band,row[col],row['e_'+col].strip(),bool(flag),row['Tel'].strip(),f'Tartaglia+2020 A{idx}'


def build():
    GROUND.mkdir(parents=True,exist_ok=True)
    # A.1 instrument labels appear after the six passbands in each printed row.
    group, hcc = [], []
    for line in moran():
        if len(line)==2:
            for x in group:
                hcc.append((*x[:5],line[1],x[-1]))
            group=[]
        else:
            group.append(line)
    assert not group
    for obj,rows in zip(SID,[list(dong()),hcc,list(tartaglia())]):
        expected={'ASASSN-15lh':17,'SN2017hcc':510,'SN2015da':790}
        if len(rows)!=expected[obj]:
            raise ValueError(f'Check published table layout for {obj} before continuing')
        with (GROUND/f'{obj}.csv').open('w') as file:
            out=csv.writer(file,lineterminator='\n')
            out.writerow(['mjd','band','mag','mag_err','is_limit','instrument','reference','system'])
            for t,b,m,e,lim,i,ref in sorted(rows,key=lambda x:float(x[0])):
                assert 10<float(m)<30 and (lim or not e or float(e)>0), (t,b,m,e)
                out.writerow([t,b,m,e,int(lim),i,ref,'Vega' if b.isupper() else 'AB'])
        print(obj,len(rows),'including',sum(x[4] for x in rows),'upper limits')
    manifest = {rel:dict(url=url,sha256=sha(CACHE/rel)) for rel,url in SOURCES.items()
                if (CACHE/rel).exists() and not rel.endswith('.zip')}
    if (CACHE/'calibrations.h5').exists():
        manifest['calibrations.h5']=dict(url=SOURCES['raw/gaia-dr4-gaiaxpy.zip'],sha256=sha(CACHE/'calibrations.h5'))
    (GROUND/'sources.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--download',action='store_true')
    if parser.parse_args().download:
        download()
    build()
