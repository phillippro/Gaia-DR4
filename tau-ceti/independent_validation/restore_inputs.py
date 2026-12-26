"""Restore missing files from the corresponding offline research ZIP.

Run from a local checkout that already contains the trusted SHA256SUMS.
Never overwrite a modified analysis file.
"""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
import argparse

ROOT=Path(__file__).resolve().parent
# The original research ZIP predates the GitHub documentation edits.
# Pin that manifest too. Every restored file must still match the local digest.
OFFLINE_MANIFEST = '3d601a91ccc2413e558c2b389c4274cb1c2387e0a9dd0e5e36745310bc4d09df'

def restore(archive):
    known=(ROOT/'SHA256SUMS').read_bytes()
    with ZipFile(archive) as z:
        matches=[p for p in z.namelist() if Path(p).name=='SHA256SUMS']
        if len(matches)!=1:
            raise ValueError('The ZIP must have exactly one study manifest.')
        archived = z.read(matches[0])
        if archived != known and sha256(archived).hexdigest() != OFFLINE_MANIFEST:
            raise ValueError('The ZIP must match this release and its trusted local manifest.')
        prefix=matches[0][:-len('SHA256SUMS')]
        writes=[]
        for line in known.decode().splitlines():
            h,k=line.split('  ',1)
            file=ROOT/k
            if Path(k).is_absolute() or '..' in Path(k).parts or ROOT not in file.resolve().parents:
                raise ValueError('Unsafe manifest path')
            if file.exists():
                if sha256(file.read_bytes()).hexdigest()!=h:
                    raise ValueError(f'Local file differs, leaving it untouched: {k}')
                continue
            if sha256(z.read(prefix+k)).hexdigest()!=h:
                raise ValueError(f'Checksum mismatch for {k}')
            writes.append((file,k))
        for file,k in writes:
            file.parent.mkdir(parents=True,exist_ok=True)
            with file.open('xb') as output:output.write(z.read(prefix+k))
        print('Restored',len(writes),'missing files. Run python3 verify.py --archive to check this copy.')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    restore(parser.parse_args().archive)
