"""Fetch the frozen Gaia sample or verify the local working cache."""
import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import time
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent


def digest(data):
    return sha256(data).hexdigest()


def fingerprint(data):
    """TAP and DataLink may reorder rows. Preserve every field as text."""
    rows = csv.reader(io.StringIO(data.decode("utf-8-sig")))
    head = next(rows)
    body = sorted(rows)
    if not body or any(len(r) != len(head) for r in body):
        raise ValueError("Empty or malformed Gaia response")
    return digest(json.dumps([head, body], separators=(',',':')).encode())


def verify(data, info):
    if digest(data) != info['sha256'] and fingerprint(data) != info['table_sha256']:
        raise ValueError("Input differs from the December snapshot. Inspect before updating inputs.json")


def cache(folder, offline=True):
    manifest = json.loads((ROOT/'inputs.json').read_text())
    hashes = {}
    for key, info in manifest['files'].items():
        dest = folder/key
        if not dest.exists() and not offline:
            for attempt in range(3):
                try:
                    print('Downloading', key, flush=True)
                    with urlopen(info['url'], timeout=120) as response:
                        data = response.read()
                    verify(data, info)
                    break
                except (OSError, ValueError) as e:
                    if attempt == 2:
                        raise RuntimeError(f'Cannot retrieve {key}') from e
                    time.sleep(2**(attempt+1))
            dest.parent.mkdir(parents=True, exist_ok=True)
            temp = dest.with_suffix('.part')
            temp.write_bytes(data)
            temp.replace(dest)
        if not dest.exists():
            raise FileNotFoundError(f"{dest} missing. Run fetch.py first")
        data = dest.read_bytes()
        try:
            verify(data, info)
        except ValueError as e:
            raise ValueError(f"{dest}: {e}") from e
        hashes[key] = digest(data)
    return hashes


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=ROOT/'work')
    parser.add_argument('--offline', action='store_true')
    args = parser.parse_args()
    print(len(cache(args.data, args.offline)), 'Gaia input files verified')
