"""Check a faster local compilation of the *same* weak-host kernel.

Optional on x86-64 with an AVX2-capable processor and Apple Clang. No source edits,
fast-math or changes of model. Production executables are never overwritten.
The serialized state contains timing metadata and an output byte offset. Inspect
the C layout directly and omit only those two fields from the state comparison.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parent
HOST=ROOT/'work/host'
OUT=HOST/'local_resume'
ANCHOR=ROOT/'results/anchors/full_125_check.txt'
FLAGS=['-std=c99','-O3','-fno-math-errno','-ffp-contract=off','-D_GNU_SOURCE',
       '-DLIBREBOUND','-DLIBREBOUNDX','-Wno-unknown-pragmas','-I.',
       '-Iwork/vendor/rebound-4.6.0/src','-Iwork/vendor/reboundx-4.6.2/src','-Wall','-Wextra']
CPU=['-march=skylake','-mprefer-vector-width=256','-mllvm','-unroll-threshold=1000']


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(path):
    return sha(path.read_bytes())


def compile_tuned(dest):
    cc=os.environ.get('CC','cc')
    dest.mkdir(parents=True,exist_ok=False)
    info={'compiler':subprocess.check_output([cc,'--version'],text=True).splitlines()[0],
          'flags':FLAGS+CPU,'inputs':{}}
    for name in ('compact.c','compact.h','allmass.h','model.h','compact'):
        info['inputs'][name]=digest(HOST/name)
    def build(src,target,flags):
        subprocess.run([cc,*flags,src,'work/obj/lib.a','-lm','-o',dest/target],
                       cwd=ROOT,check=True)
    build(HOST/'compact.c','compact',FLAGS+CPU)
    info['binary']=digest(dest/'compact')
    # Use the definitions from the actual source under both flag sets.
    source=dest/'layout.c'
    source.write_text("""
#include <stddef.h>
#define main original_driver
#include "work/host/compact.c"
#undef main
int main(void){
    printf("%zu %zu %zu %zu %zu\\n",sizeof(Progress),offsetof(Progress,cpu_s),
        sizeof(((Progress*)0)->cpu_s),offsetof(Progress,bytes),sizeof(((Progress*)0)->bytes));
    return 0;
}
""")
    layouts=[]
    for i,flags in enumerate([FLAGS,FLAGS+CPU]):
        name=f'layout{i}'
        build(source,name,flags)
        layouts.append(list(map(int,subprocess.check_output([dest/name]).split())))
    assert layouts[0]==layouts[1]
    info['layout']=layouts[0]
    return info


def normalized(prefix,layout):
    data=prefix.with_suffix('.bin').read_bytes()
    size,offset,n,pos,width=layout
    assert len(data)==size and n==width==8 and 0<offset<offset+n<pos and pos+width<=size
    return data[:offset]+data[offset+n:pos]+data[pos+width:]


def rows(prefix):
    with prefix.with_suffix('.tsv').open() as f:
        lines=list(csv.DictReader(f,delimiter='\t'))
    cpu=float(lines[-1]['cpu_s'])
    for x in lines:
        del x['cpu_s']
    return lines,cpu


def clone(prefix,copy):
    for ext in ['.tsv','.bin']:
        shutil.copyfile(prefix.with_suffix(ext),copy.with_suffix(ext))


def compare(m,folder,point,layout,reference,tuned,start=None,years=400.):
    first=float(ANCHOR.read_text().split()[7])
    if start:
        prior,cpu0=rows(start)
        t0=float(prior[-1]['yr'])
        steps0=int(prior[-1]['steps'])
        assert int(prior[-1]['resolution'])==m
        stop=t0+years
    else:
        cpu0=0.;steps0=0
        t0=float(ANCHOR.read_text().split()[2])
        stop=first+1000.
    times=[]
    for i,exe in enumerate([reference,tuned]):
        dest=folder/f'{point}-{m}-{i}'
        if start: clone(start,dest)
        subprocess.run([exe,ANCHOR,dest,str(stop),str(m),'0'],cwd=ROOT,check=True)
        data,cpu=rows(dest)
        state=normalized(dest,layout)
        assert data[-1]['reason']=='end' and float(data[-1]['yr'])==stop
        times.append(cpu-cpu0)
        if i:
            assert data==base and state==before,(point,m)
        else:
            base,before=data,state
    record=dict(start=point,resolution=m,initial_yr=t0,final_yr=stop,
                steps=int(data[-1]['steps'])-steps0,state_sha256=sha(state),
                reference_cpu_s=times[0],tuned_cpu_s=times[1],records_match=True)
    print(record,flush=True)
    return record


def verify(dest=OUT,paused=False):
    info=compile_tuned(dest)
    info['comparisons']=[]
    with tempfile.TemporaryDirectory(dir=dest) as d:
        for n in (16,32):
            def test(label,prefix=None):
                return compare(n,Path(d),label,info['layout'],HOST/'compact',dest/'compact',prefix)
            info['comparisons'].append(test('anchor'))
            if paused:
                prefix=HOST/f'weak{n}'
                assert rows(prefix)[0][-1]['reason']=='budget'
            else:
                prefix=Path(d)/f'anchor-{n}-0'
            info['comparisons'].append(test('checkpoint',prefix))
    (dest/'verification.json').write_text(json.dumps(info,sort_keys=True,indent=2)+'\n')
    return info


def verify_handoff(prefix,dest=OUT):
    """Repeat a short identical interval from copies of the exact restart point."""
    info=json.loads((dest/'verification.json').read_text())
    for name,expected in info['inputs'].items():
        assert digest(HOST/name)==expected
    assert digest(dest/'compact')==info['binary']
    row=rows(prefix)[0][-1]
    n=int(row['resolution'])
    assert row['reason']=='budget' and row['j']=='125' and n in (16,32)
    with tempfile.TemporaryDirectory(dir=dest) as d:
        record=compare(n,Path(d),'handoff',info['layout'],HOST/'compact',dest/'compact',prefix)
    info['comparisons'].append(record)
    with (dest/f'validated{n}.json').open('x') as out:
        out.write(json.dumps(info,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--paused',action='store_true',help='Use the original local stopping points if available')
    p.add_argument('--out',type=Path,default=OUT,help='A fresh directory')
    p.add_argument('--check-restart',type=Path,help='Test copies of this paused output prefix with existing builds')
    opts=p.parse_args()
    if opts.check_restart:
        verify_handoff(opts.check_restart.resolve(),opts.out.resolve())
    else:
        verify(opts.out.resolve(),opts.paused)
