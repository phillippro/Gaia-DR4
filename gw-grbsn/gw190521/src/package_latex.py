"""Package only the files needed to edit and typeset the two Letter PDFs."""
import argparse
from pathlib import Path
import stat
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT/'output/Gaia_GW190521_LaTeX.zip'
PREFIX = 'Gaia_GW190521/'
FILES = ['manuscript/'+f for f in (
    'Gaia_GW190521.tex', 'Gaia_GW190521_lines.tex', 'article.tex',
    'limits.tex', 'references.tex', 'forecasts.tex', 'aastex702.cls'
)] + ['figures/'+f+'.pdf' for f in ('flux','colour','rise','gap')] + ['src/build.sh']
README = """A Thermal Flux Limit on the Microlensing Interpretation of the Flare after GW190521
Unrefereed working draft, 30 December 2026

Edit manuscript/article.tex, limits.tex and references.tex. The two wrappers
share the same text, table (forecasts.tex) and four figures. Keep the folder
structure intact. The AASTeX class retains its original LPPL notice.

Use a full TeX Live installation with pdflatex. From the extracted
Gaia_GW190521 folder, run

    bash src/build.sh

This writes the reading and line-numbered PDFs to output/pdf/. Alternatively,
run pdflatex three times on Gaia_GW190521.tex from inside manuscript/, or
use Gaia_GW190521_lines.tex for line numbers. No Python or network required.

Data, code, table generator, assumptions and validation
https://github.com/phillippro/Gaia-DR4/tree/main/gw-grbsn/gw190521
"""


def payload():
    return {PREFIX+'README.txt':README.encode('ascii'),
            **{PREFIX+f:(ROOT/f).read_bytes() for f in FILES}}


def verify(path=ARCHIVE):
    expected = payload()
    with zipfile.ZipFile(path) as archive:
        if sorted(archive.namelist()) != sorted(expected):
            raise ValueError('Unexpected LaTeX archive contents')
        for key,data in expected.items():
            if archive.read(key) != data:
                raise ValueError('Stale source file in archive: '+key)


def build():
    ARCHIVE.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ARCHIVE.parent) as work:
        tmp = Path(work)/ARCHIVE.name
        with zipfile.ZipFile(tmp,'w') as archive:
            for key,data in sorted(payload().items()):
                info = zipfile.ZipInfo(key,(2026,12,30,0,0,0))
                info.create_system = 3
                mode = 0o755 if key.endswith('.sh') else 0o644
                info.external_attr = (stat.S_IFREG | mode) << 16
                archive.writestr(info,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
        verify(tmp)
        tmp.replace(ARCHIVE)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true',help='Check the existing ZIP without writing.')
    args = parser.parse_args()
    if args.verify:
        verify()
    else:
        build()
    print('Verified',len(FILES),'typesetting files and README.txt in',ARCHIVE.name)
