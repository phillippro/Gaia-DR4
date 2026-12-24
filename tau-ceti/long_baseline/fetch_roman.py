"""Fetch optional, checksum-pinned inputs for the Tau Ceti CGI calculation.

The offline calculator, figures and public results require no downloads.
This step is needed only to rerun the Roman exposure model.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parent
MANIFESTS = ROOT / 'results/imaging/roman/inputs'
DEST = ROOT / 'work/imaging/roman/inputs'


def raw_url(url):
    if url.startswith('https://atmos.nmsu.edu/'):
        return url
    if url.startswith('https://github.com/roman-corgi/') and '/blob/' in url:
        return url.replace('github.com/', 'raw.githubusercontent.com/').replace('/blob/', '/')
    raise ValueError('Unexpected source '+url)


def fetch(offline):
    DEST.mkdir(parents=True, exist_ok=True)
    count = 0
    for name in ('github.json', 'spectrum.json'):
        manifest = (MANIFESTS/name).read_bytes()
        for path, meta in json.loads(manifest).items():
            target = DEST/path
            if DEST.resolve() not in target.resolve().parents:
                raise ValueError('Path outside cache')
            url = raw_url(meta['url'])
            if target.exists():
                data = target.read_bytes()
            elif offline:
                raise FileNotFoundError(str(target))
            else:
                request = Request(url, headers={'User-Agent': 'Gaia-DR4-Tau-Ceti/1.0'})
                with urlopen(request, timeout=60) as response:
                    data = response.read()
            if sha256(data).hexdigest() != meta['sha256']:
                raise ValueError('Checksum mismatch. Review the local cache and source for '+path)
            if not target.exists():
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(data)
            count += 1
        (DEST/name).write_bytes(manifest)
    print('Verified',count,'model and albedo inputs.')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--offline', action='store_true', help='Only verify existing local files')
    fetch(cli.parse_args().offline)
