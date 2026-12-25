"""Build a self-contained archive for offline table checks. Never submits jobs."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import sources

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
ZIP=HERE/'output/HAT-P-7-paired.zip'
FIGURES=['results/'+name+'.png' for name in ('paired','loss-history','period-tilt','stellar-tide')]
SUPPORT=['hat-p-7-cascade/batch/'+s for s in ('screen.py','analyse.py','windows.py','figures.py','tidal.py','README.txt')]
SUPPORT+=['hat-p-7-cascade/postdoc/HAT-P-7_Postdoc_EN.pdf']
SUPPORT+=['recheck/'+s for s in ('README.md','requirements.txt','compare.py','imaging.py',
                                 'screen_kpf.py','boundary.py','test_recheck.py','report.py',
                                 'output/pdf/HAT-P-7_recheck.pdf','results/comparison.png')]
SUPPORT+=['HAT-P-7c_analysis/'+s for s in ('predict.py','aotest.py','testcp.py','cp.py',
                                           'fft.py','README.txt')]
SUPPORT+=['HAT-P-7c_KPF/START.md','HAT-P-7_NRM_analysis/fit.py','hat-p-7-cascade/README.md']
SUPPORT+=['recheck/results/'+s for s in ('initial.tsv','branches.tsv','tests.tsv','imaging.tsv',
                                        'boundary.tsv','run.json','imaging.json')]
DESCR="""# HAT-P-7 paired orbit experiment

Start with [the research note](direct/output/pdf/HAT-P-7-direct.pdf) or
[the conclusions and limitations](direct/README.md). Inspect both branches of each
[pair at 2 Myr](direct/results/pairs_2myr.tsv) or see the figures showing
[the original matched pairs](direct/results/paired.png) and
[the timing of losses](direct/results/loss-history.png).
The [period and tilt comparison](direct/results/period-tilt.png) shows how closely
the simulated orbits resemble HAT-P-7 b. The [stellar tide test](direct/results/stellar-tide.png)
tracks the one retrograde orbit from its saved state after capture.

The [run guide](direct/REPRODUCE.md) and [data dictionary](direct/DATA.md) explain
the starting states and table audit. [The historical comparison](direct/earlier.md)
explains which labels can be recovered from the original figures.
The [earlier imaging and WHFast checks](recheck/README.md)
include the scripts, the supporting tables and the original sampler's start
routine. The pilot spectra, frames, posterior, original non-KPF batch and
machine-specific restarts are excluded. The historical notes refer to files
in the [full repository](https://github.com/phillippro/Gaia-DR4/tree/main/hat-p-7).
The original, unmodified REBOUND and REBOUNDx source distributions,
including their license files, are in direct/work/vendor.

From this directory, run shasum -a 256 -c MANIFEST.sha256 on macOS or
sha256sum -c MANIFEST.sha256 on Linux. From direct, run python -m unittest -q
and python rebuild.py --out work/audit after installing the dependencies.
The table check is offline and makes no cluster requests.
"""


def collect():
    required=['README.md','REPRODUCE.md','DATA.md','output/pdf/HAT-P-7-direct.pdf',
              'results/audit.json','results/decay_check.tsv',*FIGURES]
    for path in required:
        if not (HERE/path).is_file(): raise FileNotFoundError(path)
    sources.verify()
    members={ROOT/path for path in SUPPORT}
    for pattern in ('*.c','*.h','*.py','*.sh','*.md','*.sha256','requirements.txt',
                    'slurm/*.sh','slurm/*.py','slurm/*.tsv','inputs/*.txt','inputs/*.json',
                    'inputs/*.tsv','validation/*.h','validation/*.py','results/*.tsv','results/*.tsv.gz',
                    'results/*.psv','results/*.txt','results/*.json','results/*.sha256',
                    'results/anchors/*.txt',*FIGURES,
                    'output/pdf/HAT-P-7-direct.pdf'):
        members.update(HERE.glob(pattern))
    members.update(HERE/'work/vendor'/name for name in sources.URLS)
    files={'START.md':DESCR.encode()}
    for path in sorted(members):
        if not path.is_file() or path.is_symlink() or ROOT not in path.resolve().parents:
            raise ValueError(path)
        name=path.relative_to(ROOT).as_posix()
        if name.startswith('direct/work/') and path.name not in sources.URLS: raise ValueError(name)
        if path.stat().st_size>10_000_000: raise ValueError('Check package size '+name)
        raw=path.read_bytes()
        if any(marker in raw for marker in [str(Path.home()).encode()+b'/',b'@'+b'pilogin.',
                                            b'@'+b'sylogin.',b'/'+b'dssg/']):
            raise ValueError('Non-portable path in '+name)
        files[name]=raw
    manifest=''.join(f'{sha256(raw).hexdigest()}  {key}\n' for key,raw in sorted(files.items()))
    files['MANIFEST.sha256']=manifest.encode()
    return files


def package(target):
    data=collect()
    target.parent.mkdir(parents=True,exist_ok=True)
    tmp=target.with_suffix('.zip.part')
    with ZipFile(tmp,'w') as z:
        for name,raw in sorted(data.items()):
            info=ZipInfo('hat-p-7/'+name,date_time=(2026,12,23,0,0,0))
            info.compress_type=ZIP_DEFLATED
            info.create_system=3
            info.external_attr=(0o100755 if name.endswith('.sh') else 0o100644)<<16
            z.writestr(info,raw,compresslevel=9)
    with ZipFile(tmp) as z:
        assert z.testzip() is None and len(z.infolist())==len(data)
        assert all(z.read('hat-p-7/'+key)==value for key,value in data.items())
    tmp.replace(target)
    digest=sha256(target.read_bytes()).hexdigest()
    target.with_suffix('.zip.sha256').write_text(f'{digest}  {target.name}\n')
    print('Archive',target,len(data),'files',target.stat().st_size,'bytes',digest,flush=True)


def validate_new_archive(target,native):
    """Only run on the archive just generated from the present checkout."""
    with tempfile.TemporaryDirectory(dir=HERE/'work',prefix='unpack-') as stage:
        with ZipFile(target) as z:
            z.extractall(stage)
        base=Path(stage)/'hat-p-7'
        for line in (base/'MANIFEST.sha256').read_text().splitlines():
            digest,path=line.split('  ',1)
            assert sha256((base/path).read_bytes()).hexdigest()==digest,path
        folder=base/'direct'
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        def call(*args):
            subprocess.run([sys.executable,*args],cwd=folder,env=env,check=True)
        subprocess.run([sys.executable,'-m','unittest','-q'],cwd=base/'recheck',env=env,check=True)
        call('-m','unittest','-q')
        call('historical.py','--verify-figure')
        call('rebuild.py','--out','work/replayed')
        call('prepare.py')
        call('replicate.py')
        for name in ['states.txt','rep_states.txt']:
            assert (folder/'inputs'/name).read_bytes()==(folder/'work/recreated'/name).read_bytes()
        if native: call('check_native.py')
        call('report.py')
        for name in [*FIGURES,'output/pdf/HAT-P-7-direct.pdf']:
            assert (folder/name).read_bytes()==(HERE/name).read_bytes(),name
        print('Fresh extraction verified. All digests, tests, tables, states and figures agree.',flush=True)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions must be enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true',help='Rebuild from the newly generated archive')
    parser.add_argument('--native',action='store_true',help='Include a new native build during verification')
    args=parser.parse_args()
    package(ZIP)
    if args.verify or args.native:
        validate_new_archive(ZIP,args.native)
