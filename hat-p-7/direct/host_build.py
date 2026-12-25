"""Build and check the isolated, conditional stellar-lag experiment (host.md)."""
import csv
import os
from pathlib import Path
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parent
ANCHOR=ROOT/'results/anchors/full_125_check.txt'


def build(root=ROOT):
    """Use the same four-body implementation but give checkpoints a distinct ID."""
    dest=root/'work/host'
    dest.mkdir(exist_ok=True)
    for name in ['compact.c','compact.h','allmass.h','model.h']:
        source=(root if name=='model.h' else root/'work/fixed4')/name
        code=source.read_text()
        if name=='model.h':
            assert code.count('i?Qp:1e7')==1
            code=code.replace('i?Qp:1e7','i?Qp:1e8')
        if name=='compact.c':
            for needle,sub in [
                ('0x454948414c4c4d01ULL','0x5745414b41313235ULL'),
                ('REQUIRE(a.data.n==4);','REQUIRE(a.data.n==4 && a.data.j==125 && a.Qp==1.e4);'),
                ('setup(s,&f,&p,&x.y);','REQUIRE(fabs(f.lag[0]*2.e8*a.data.mean_motion-1.)<1.e-14);'
                                      'REQUIRE(fabs(f.lag[1]*2.e4*a.data.mean_motion-1.)<1.e-14);'
                                      'setup(s,&f,&p,&x.y);')]:
                assert code.count(needle)==1
                code=code.replace(needle,sub)
        (dest/name).write_text(code)
    flags=['-std=c99','-O3','-fno-math-errno','-ffp-contract=off','-D_GNU_SOURCE',
           '-DLIBREBOUND','-DLIBREBOUNDX','-Wno-unknown-pragmas','-I.',
           '-Iwork/vendor/rebound-4.6.0/src','-Iwork/vendor/reboundx-4.6.2/src',
           '-Wall','-Wextra']
    # host_ias.c uses the original header and adjusts tau in REBOUNDx at run time.
    for source,exe in [(dest/'compact.c','compact'),(root/'host_ias.c','ias')]:
        subprocess.run([os.environ.get('CC','cc'),*flags,str(source),
                        'work/obj/lib.a','-lm','-o',str(dest/exe)],cwd=root,check=True)
    return dest


def verify(root=ROOT,anchor=ANCHOR):
    folder=build(root)
    first=float(anchor.read_text().split()[7])
    end=first+555.
    ref=subprocess.check_output([folder/'ias',anchor,'--short'],cwd=root,text=True)
    y=list(csv.DictReader(ref.splitlines(),delimiter='\t'))[-1]
    assert int(y['warnings'])==0 and float(y['yr'])==end
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        for m in (16,32):
            path=Path(tmp)/str(m)
            subprocess.run([folder/'compact',anchor,path,str(end),str(m),'0'],check=True,cwd=root)
            with path.with_suffix('.tsv').open() as stream:
                x=list(csv.DictReader(stream,delimiter='\t'))[-1]
            assert float(x['yr'])==end and x['reason']=='end'
            errors={k:abs(float(x[k])-float(y[k])) for k in ('a','e','psi','wA','wb')}
            assert errors['a']/float(y['a'])<.001 and errors['e']<.001 and errors['psi']<.1
            assert float(x['psi'])>90 and float(y['psi'])>90
            print('Conditional weak stellar tide',m,'short comparison',errors,flush=True)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    verify()
