"""Retrieve only absent C source distributions and reject a checksum mismatch."""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

HERE=Path(__file__).resolve().parent
URLS={
    'rebound-4.6.0.tar.gz':
        'https://files.pythonhosted.org/packages/05/b6/b87f41a6997f9f3768d00e44105aec01351fbb871f93a8215dca363f83b8/rebound-4.6.0.tar.gz',
    'reboundx-4.6.2.tar.gz':
        'https://files.pythonhosted.org/packages/5e/1f/9590b0cddd2577cea217aaa59184ba6e7908bb459ec7e5ce02b242dda828/reboundx-4.6.2.tar.gz',
}


def verify():
    folder=HERE/'work/vendor'
    folder.mkdir(exist_ok=True,parents=True)
    for row in (HERE/'sources.sha256').read_text().splitlines():
        digest,name=row.split()
        dest=folder/name
        if not dest.exists():
            with urlopen(URLS[name],timeout=60) as src:
                raw=src.read()
            if sha256(raw).hexdigest()!=digest:
                raise ValueError('Checksum mismatch for '+name)
            with dest.open('xb') as f: f.write(raw)
        if sha256(dest.read_bytes()).hexdigest()!=digest:
            raise ValueError('Existing source checksum mismatch for '+name)
        print('Verified',name)


if __name__=='__main__':
    verify()
