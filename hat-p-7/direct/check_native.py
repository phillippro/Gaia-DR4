"""Build in scratch, test restart fidelity and compare both force models to REBOUNDx."""
import csv
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import sources
import fixed_bodies
import host_build
import from_start

ROOT=Path(__file__).resolve().parent


def read_last(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))[-1]


def run(folder,*args):
    args=list(map(str,args))
    print('+',' '.join(args),flush=True)
    subprocess.run(args,cwd=folder,check=True)


def resume(folder,gr):
    sub=folder/('direct'+str(gr))
    a,b=sub/'all',sub/'pause'
    a.mkdir(parents=True)
    b.mkdir()
    for d,budget in [(a,0),(b,0.001),(b,0)]:
        run(folder,'./work/direct',57,d,4000,budget,0,'1e-8',10000,gr)
        if budget:
            assert read_last(b/'057/latest.tsv')['reason']=='budget'
    f=read_last(a/'057/latest.tsv')
    g=read_last(b/'057/latest.tsv')
    # Exclude wall and CPU seconds. Save cadence may also change diagnostic extrema.
    assert f['reason']==g['reason']=='age'
    for k in f:
        if k not in ('wall_s','cpu_s','max_dL_L','max_dL_Lb','max_abs_dE'):
            assert f[k]==g[k],(gr,k,f[k],g[k])
    assert read_last(a/'057/trace.tsv')==read_last(b/'057/trace.tsv')
    print('Verified branch 57 after an actual mid-interval restart, gr =',gr,flush=True)


def compact(folder,group,j,gr):
    model='./work/allmass/' if gr else './work/'
    anchor=ROOT/'results/anchors'/f'{group}_{j:03d}_check.txt'
    top=anchor.read_text().splitlines()[0].split()
    assert -int(top[8])==gr
    stop=int(float(top[2]))+120
    d=folder/group
    d.mkdir()
    for n in [16,32]:
        all_run=d/f'all{n}'
        part=d/f'part{n}'
        for out,budget in [(all_run,0),(part,.001),(part,0)]:
            run(folder,model+'compact',anchor,out,stop,n,budget)
            if budget: assert read_last(out.with_suffix('.tsv'))['reason']=='budget'
        a,b=[read_last(p.with_suffix('.tsv')) for p in [all_run,part]]
        assert a['reason']==b['reason']=='end'
        for k in a:
            if k not in ('cpu_s','max_dL_Lb'):
                assert a[k]==b[k],(group,n,k,a[k],b[k])
    # Compare 12 additional years by continuing the split method or handing it off.
    run(folder,model+'handoff',anchor,all_run.with_suffix('.bin'),d/'transfer.txt')
    run(folder,model+('rep_bridge' if group=='rep' else 'bridge'),d/'transfer.txt',d)
    run(folder,'./work/rep' if group=='rep' else './work/direct',j,d,stop+12,0,0,top[5],top[6],gr)
    run(folder,model+'compact',anchor,all_run,stop+12,32,0)
    x=read_last(all_run.with_suffix('.tsv'))
    y=read_last(d/f'{j:03d}/latest.tsv')
    assert int(y['gr'])==gr and y['reason']=='age' and float(x['yr'])==float(y['yr'])
    errors={k:abs(float(x[k])-float(y[k])) for k in ('a','e','psi','wA','wb')}
    assert errors['a']/float(y['a'])<1.e-3 and errors['e']<.001 and errors['psi']<.1
    print('Verified two split restarts and IAS15 transfer for',group,errors,flush=True)


def test(folder):
    for name in ['*.c','*.h','build.sh','build_allmass.py','sources.sha256']:
        for original in ROOT.glob(name):
            shutil.copyfile(original,folder/original.name)
    (folder/'work/vendor').mkdir(parents=True)
    for name in sources.URLS:
        shutil.copyfile(ROOT/'work/vendor'/name,folder/'work/vendor'/name)
    shutil.copytree(ROOT/'inputs',folder/'inputs')
    run(folder,'bash','build.sh','checks','full_check','decay_test','direct','control','no_c','rep','endpoints',
        'validation','compact','bridge','handoff','rep_bridge','anchor','rep_anchor')
    run(folder,sys.executable,'build_allmass.py')
    run(folder,'./work/checks')
    run(folder,'./work/full_check')
    run(folder,'./work/decay_test')
    for j in [124,125]:
        run(folder,'./work/control',j,1000,'1e-10')
        run(folder,'./work/no_c',j,1000)
    anchors=sorted((ROOT/'results/anchors').glob('*_check.txt'))
    central=[p for p in anchors if p.read_text().split()[8]=='0']
    full=[p for p in anchors if p.read_text().split()[8]=='-1']
    assert central and full and len(anchors)==len(central)+len(full)
    run(folder,'./work/validation',*central)
    run(folder,'./work/allmass/validation',*full)
    run(folder,'./work/allmass/test',*full)
    fixed_bodies.verify(folder)
    host_build.verify(folder)
    # Compare the regenerated conditional kernel to the exact source used at
    # both sites. Native executables themselves can be compiler dependent.
    from hashlib import sha256
    for row in (ROOT/'host.sha256').read_text().splitlines():
        expected,path=row.split()
        if path.startswith('work/host/') and Path(path).suffix in ('.h','.c'):
            assert sha256((folder/path).read_bytes()).hexdigest()==expected,path
    from_start.verify_build(folder)
    for gr in [0,1]:
        resume(folder,gr)
    # Check the read-only endpoint exporter against each fresh resume comparison.
    from endpoints import local_export,verify
    from audit import check_inputs
    (folder/'runs').mkdir()
    for gr in [0,1]:
        name='direct'+str(gr)
        (folder/name/'all').rename(folder/'runs'/name)
    local_export(folder,folder/'work/endpoints',['direct0','direct1'],folder/'endpoints.tsv.gz')
    run(folder,sys.executable,ROOT/'slurm/collect.py','direct0','direct1','--out',folder)
    assert len(verify(folder,check_inputs()))==2
    for g,j,gr in [('main',97,0),('rep',55,0),('full',125,1)]:
        compact(folder,g,j,gr)
    print('All native checks passed with',len(anchors),'anchor states')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    sources.verify()
    with tempfile.TemporaryDirectory(prefix='check-',dir=ROOT/'work') as tmp:
        test(Path(tmp))
