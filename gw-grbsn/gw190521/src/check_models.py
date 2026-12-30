"""Check reconstructed NumPy array bytes independently of ZIP compression.

This is a strict reference-environment check. On other platforms, inspect
numerical differences with the scientific tests and compare_replay.py.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def read_ledger():
    by_file = {}
    with (ROOT/'checks/model_arrays.csv').open(newline='') as stream:
        for row in csv.DictReader(stream):
            name = row['file']
            block = by_file.setdefault(name,{})
            member = row['array']
            if member in block or Path(name).name != name or not name.endswith('.npz'):
                raise ValueError('Invalid model ledger entry')
            block[member] = (int(row['bytes']),row['sha256'])
    if len(by_file) != 26 or sum(map(len,by_file.values())) != 330:
        raise ValueError('Incomplete model ledger')
    return by_file


def verify(folder):
    expected = read_ledger()
    missing = [name for name in expected if not (folder/name).is_file()]
    if missing:
        raise SystemExit('Missing %d files. Run python3 src/restore_models.py first.' % len(missing))
    differences = []
    for name,block in expected.items():
        with zipfile.ZipFile(folder/name) as z:
            if sorted(z.namelist()) != sorted(block):
                raise ValueError('Different set of arrays in '+name)
            for member,record in block.items():
                payload = z.read(member)
                if (len(payload),hashlib.sha256(payload).hexdigest()) != record:
                    differences.append(name+' / '+member)
    if differences:
        raise SystemExit('Different array bytes in %d entries. Check solver version, '
                         'platform and numerical results.\n'%len(differences)+'\n'.join(differences))
    print('All 330 arrays in 26 model files matched the reference bytes.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path,nargs='?',default=ROOT/'results')
    verify(p.parse_args().folder)
