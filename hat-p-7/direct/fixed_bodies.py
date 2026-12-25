"""Let the compiler unroll the existing all-mass calculation for exactly 3 or 4 bodies.

These binaries are used locally only, for the supplementary prograde trajectories.
The dynamic executable remains the reference. Neither the formulas nor the order
of operations of the C expressions changes.
"""
import csv
from hashlib import sha256
from pathlib import Path
import os
import subprocess
import tempfile

HERE=Path(__file__).resolve().parent


def build(n,root=HERE):
    assert n in (3,4)
    dest=root/'work'/f'fixed{n}'
    dest.mkdir(exist_ok=True)
    src=root/'work/allmass/src'
    for path in [src/'compact.c',src/'compact.h',root/'allmass.h']:
        code=path.read_text()
        if path.name=='compact.c':
            needle='Anchor a=get_anchor(argv[1]);'
            assert code.count(needle)==1
            code=code.replace(needle,needle+f'REQUIRE(a.data.n=={n});')
            code=code.replace('p->n==4',f'{n}==4')
        if path.name=='compact.h':
            first=code.index('static inline void geometry')
            code=code[:first]+code[first:].replace('p->n',str(n))
        if path.name=='allmass.h':
            assert code.count('const int n=p->n;')==2
            code=code.replace('const int n=p->n;',f'const int n={n};')
        (dest/path.name).write_text(code)
    flags=['-std=c99','-O3','-fno-math-errno','-ffp-contract=off','-D_GNU_SOURCE',
           '-DLIBREBOUND','-DLIBREBOUNDX','-I.','-Iwork/vendor/rebound-4.6.0/src',
           '-Iwork/vendor/reboundx-4.6.2/src','-Wall','-Wextra']
    exe=dest/'compact'
    subprocess.run([os.environ.get('CC','cc'),*flags,str(dest/'compact.c'),
                    'work/obj/lib.a','-lm','-o',str(exe)],cwd=root,check=True)
    return exe


def columns(path):
    with path.open() as f:
        for v in csv.DictReader(f,delimiter='\t'):
            del v['cpu_s']
            yield v


def verify(root=HERE,anchors=HERE/'results/anchors',years=24):
    """Check all saved values except CPU seconds. Short checks use both step sizes."""
    exes={n:build(n,root) for n in [3,4]}
    reference=root/'work/allmass/compact'
    with tempfile.TemporaryDirectory(dir=root/'work') as tmp:
        for j in (13,110,111,147):
            anchor=anchors/f'full_{j:03d}_check.txt'
            fields=anchor.read_text().split()
            n=int(fields[1])
            assert n==3+j%2 and int(fields[0])==j and int(fields[8])==-1
            end=float(fields[2])+years
            for m in [16,32]:
                tables=[]
                for k,exe in enumerate((reference,exes[n])):
                    prefix=Path(tmp)/f'{j}_{m}_{k}'
                    subprocess.run([exe,anchor,prefix,str(end),str(m),'0'],cwd=root,
                                   stdout=subprocess.DEVNULL,check=True)
                    rows=list(columns(prefix.with_suffix('.tsv')))
                    assert rows[-1]['reason']=='end' and float(rows[-1]['yr'])==end
                    tables.append(rows)
                assert tables[0]==tables[1],(j,m)
                print('All-mass agreement',j,n,m,years,'yr',rows[-1]['steps'],'steps')
    for exe in [reference,*exes.values()]:
        print(sha256(exe.read_bytes()).hexdigest(),exe.relative_to(root))


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run with assertions enabled')
    verify()
