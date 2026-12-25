"""Build a physically separate all-mass version of the compact-orbit supplement.

Leave the checksum-pinned central GR sources and binary unchanged. Share the drift,
spin, midpoint, monitoring and checkpoint logic. Each substitution must be unique.
The new driver uses distinct anchor tags and checkpoint magic to prevent mixing.
"""
import argparse
from pathlib import Path
import os
import subprocess


ROOT=Path(__file__).resolve().parent
OUT=ROOT/'work'/'allmass'
SRC=OUT/'src'
TARGETS=('anchor','bridge','handoff','compact','validation')
CHANGES={
  'anchor.c': [('z.gr==0','z.gr==1 && z.code==0 && z.inside && z.times[HJ]>=0.'),
               ('z.times[HJ],z.code,z.inside','z.times[HJ],-1,z.inside')],
  'compact.h':[
    ('a.code==0','a.code==-1'),
    ('typedef struct {double inv2,shape,gravity,damping;} Pair;',
     '#include "allmass.h"\ntypedef struct {double inv2,shape,gravity,damping;} Pair;'),
    ('Pair tide[2][4];','Pair tide[2][4];\n    Field field;'),
    ('p->gr==0 || p->gr==-1','p->gr==1'),
    ('for(int i=1;i<n;i++) g->newt[i]=plus(g->mono[i],g->pert[i]);',
     'build_field(&g->field,p,y);'),
    ('        if(p->gr==0) out->dv[i]=plus(out->dv[i],pn(g,i,v[i]));',''),
    ('    V x=g->pos[1],u=v[1];',
     '    add_allmass(&g->field,p,v,out->dv);\n    V x=g->pos[1],u=v[1];')],
  'compact.c': [('0x434f4d5041435401ULL','0x454948414c4c4d01ULL'),
                ('a.Qp,0,a.spin','a.Qp,1,a.spin')],
  'handoff.c': [('a.Qp,0,a.spin','a.Qp,1,a.spin'),('a.first,0,inside','a.first,-1,inside')],
  'bridge.c': [('a.Qp,0,a.spin','a.Qp,1,a.spin'),('z.gr=0','z.gr=1')],
  'validation.c': [('1.e4,0,spins','1.e4,1,spins')]
}


def configure(targets):
    SRC.mkdir(exist_ok=True,parents=True)
    for name,changes in CHANGES.items():
        s=(ROOT/name).read_text()
        for a,b in changes:
            if s.count(a)!=1: raise ValueError(f'{name} requires a unique match for {a}')
            s=s.replace(a,b)
        (SRC/name).write_text(s)
    if not (ROOT/'work/obj/lib.a').exists(): subprocess.run(['bash','build.sh'],check=True)
    flags=['-std=c99','-O3','-fno-math-errno','-ffp-contract=off','-D_GNU_SOURCE',
           '-DLIBREBOUND','-DLIBREBOUNDX','-Wno-unknown-pragmas','-I.',
           '-Iwork/vendor/rebound-4.6.0/src','-Iwork/vendor/reboundx-4.6.2/src','-Wall','-Wextra']
    for target in targets:
        subprocess.run([os.environ.get('CC','cc'),*flags,'work/allmass/src/'+target+'.c',
                        'work/obj/lib.a','-lm','-o','work/allmass/'+target],check=True)
    if 'validation' in targets:
        subprocess.run([os.environ.get('CC','cc'),*flags,'allmass_test.c',
                        'work/obj/lib.a','-lm','-o','work/allmass/test'],check=True)


if __name__=='__main__':
    os.chdir(ROOT)
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--anchor-only',action='store_true')
    opt=ap.parse_args()
    configure(['anchor'] if opt.anchor_only else TARGETS)
