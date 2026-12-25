"""Offline checks for the complete postdoc handoff. Use Python 3.9 or newer."""
import hashlib
from pathlib import Path
import subprocess
import sys
from prepare import ROOT, RV, require


def manifest(directory):
    location=directory/'SHA256SUMS'
    records={}
    for line in location.read_text(encoding='utf-8').splitlines():
        digest,key=line.split('  ',1)
        p=Path(key)
        require(not p.is_absolute() and '..' not in p.parts and key not in records, 'manifest path '+key)
        records[key]=digest
    for key,expected in records.items():
        path=directory/key
        require(path.is_file() and not path.is_symlink(), 'file missing or symlink '+key)
        actual=hashlib.sha256(path.read_bytes()).hexdigest()
        require(actual==expected, 'changed input '+key)
    print('Verified',len(records),'SHA-256 entries in', directory.name, flush=True)


def run(cwd,*args):
    print('\nRunning', ' '.join(args),'in',cwd.name,flush=True)
    subprocess.run([sys.executable,'-B',*args],cwd=cwd,check=True)


if __name__=='__main__':
    if sys.version_info < (3,9):
        raise SystemExit('Python 3.9 or newer is required')
    if (ROOT/'SHA256SUMS').is_file():
        manifest(ROOT)
    elif RV.parent==ROOT:
        raise SystemExit('Missing handoff SHA256SUMS')
    else:
        print('Local working tree. Handoff digest checks apply to a packaged copy.', flush=True)
    manifest(RV)
    run(RV,'audit.py')
    run(RV,'-m','unittest','-v','test_audit')
    run(ROOT,'tools/check_gaia.py')
    run(ROOT,'tools/prepare.py')
    run(ROOT,'tools/trials.py')
    run(ROOT,'-m','unittest','discover','-s','tools','-v')
    print('\nAll checks passed. This verifies the pilot, arithmetic and trial design only.')
