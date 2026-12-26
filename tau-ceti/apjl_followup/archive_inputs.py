#!/usr/bin/env python3
"""Check the frozen data or, when requested, retrieve missing public inputs.

No credentials are required. Existing files are never replaced. Study inputs
are kept under raw/ and tmp/. See Reproduce.md about live archive changes.
"""
from pathlib import Path, PurePosixPath
from urllib.parse import urlparse
import argparse, hashlib, json, shutil, subprocess, tempfile, zipfile
HERE=Path(__file__).resolve().parent
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as stream:
        for block in iter(lambda:stream.read(1<<19),b''):h.update(block)
    return h.hexdigest()
def contained(root,rel):
    if PurePosixPath(rel).is_absolute() or '..' in PurePosixPath(rel).parts:
        raise ValueError(rel)
    path=root/rel
    if root.resolve() not in path.resolve().parents:raise ValueError(rel)
    return path
def records():
    d=json.loads((HERE/'sources.json').read_text())['files']
    for k,v in d.items():
        if not k.startswith(('raw/','tmp/')):raise ValueError(k)
        contained(HERE,k)
        if 'url' in v:
            origin=urlparse(v['url'])
            if origin.scheme!='https' or origin.username or origin.password:raise ValueError(k)
    return d
def obtain(v,p,live=False):
    if p.exists():raise FileExistsError(p)
    p.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=p.parent) as root:
        dst=Path(root)/'payload'
        cmd=['curl','--fail','--location','--silent','--show-error','--proto','=https',
             '--proto-redir','=https','--connect-timeout','60','--max-time','1800',
             '--retry','3','--retry-delay','10','--output',str(dst)]
        if v.get('accept'):cmd+=['--header','Accept: '+v['accept']]
        subprocess.run(cmd+['--url',v['url']],check=True)
        if not dst.exists() and v.get('bytes')==0:dst.touch()
        if not dst.exists() or (dst.stat().st_size==0 and v.get('bytes')!=0):
            raise RuntimeError('Missing content in '+p.name)
        if digest(dst)!=v['sha256']:
            if not live or v['group'] not in ['data','field']:
                raise RuntimeError('Different bytes returned for '+p.name+'. See --live and Reproduce.md.')
            print('Live response differs from the reference snapshot',p.name,flush=True)
        with dst.open('rb') as src, p.open('xb') as out:shutil.copyfileobj(src,out)
def extract_hip(d):
    k='tmp/hip2java.zip'
    f=HERE/k
    if digest(f)!=d[k]['sha256']:raise ValueError('Different Hipparcos archive')
    with zipfile.ZipFile(f) as z:
        for key,v in d.items():
            if v.get('parent')!=k:continue
            p=contained(HERE,key)
            if p.exists():continue
            m=z.getinfo(v['member'])
            if m.file_size!=v['bytes'] or m.file_size>50000:raise ValueError(key)
            data=z.read(m)
            if hashlib.sha256(data).hexdigest()!=v['sha256']:raise ValueError(key)
            p.parent.mkdir(parents=True,exist_ok=True)
            with p.open('xb') as out:out.write(data)
def check_inherited():
    ok=0;bad=[]
    for row in (HERE/'inherited.sha256').read_text().splitlines():
        h,k=row.split(None,1)
        if not k.startswith(('../independent_validation/','../orbit_geometry/')):raise ValueError(k)
        p=contained(HERE.parent,k[3:])
        if p.is_file() and digest(p)==h:ok+=1
        else:bad.append(k)
    return ok,bad
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('groups',nargs='*',help='data, field, extracted, hip2, article, tex, inherited. Default checks all analysis inputs except external articles, TeX and the parent Hipparcos ZIP.')
    parser.add_argument('--get',action='store_true',help='Retrieve missing inputs sequentially using HTTPS. Retain any existing files.')
    parser.add_argument('--live',action='store_true',help='Accept different response bytes only for the data and field groups. Use in a separate copy and check the reductions.')
    a=parser.parse_args()
    groups=set(a.groups or ['data','field','extracted','inherited'])
    d=records()
    if groups-({'inherited'}|{v['group'] for v in d.values()}):parser.error('Unrecognized group')
    if a.get:
        if 'extracted' in groups and any(v['group']=='extracted' and not (HERE/k).exists() for k,v in d.items()):
            groups.add('hip2')
        for k,v in d.items():
            if v['group'] not in groups or 'url' not in v:continue
            p=contained(HERE,k)
            if not p.exists():
                print('Retrieving',k,flush=True)
                obtain(v,p,a.live)
        if 'hip2' in groups:extract_hip(d)
    ok=0;bad=[];changed=[]
    if 'inherited' in groups:ok,bad=check_inherited()
    for k,v in d.items():
        if v['group'] not in groups:continue
        p=contained(HERE,k)
        if k=='tmp/aastex702.zip' and not p.is_file():p=HERE/'vendor'/p.name
        if not p.is_file():bad.append(k)
        elif digest(p)==v['sha256']:ok+=1
        elif a.live and v['group'] in ['data','field']:changed.append(k)
        else:bad.append(k)
    print(ok,'exact matches,',len(changed),'changed public responses,',len(bad),'missing or mismatched files')
    for k in changed:print('Changed',k)
    if bad:
        for k in bad:print('Check',k)
        raise SystemExit(1)
if __name__=='__main__':main()
