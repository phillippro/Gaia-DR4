"""Optional replay from the local 16-file imaging and KPF pilot, separate from the public tables."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile

import pandas as pd

from prepare import ROOT, INPUT
import screen_kpf


def read_inputs(source,out):
    """Copy only identified files with matching digests. Never run code from a data archive."""
    files=json.loads((INPUT/'imaging.json').read_text())['sha256']
    assert len(files)==16 and all(k==Path(k).name and k not in {'.','..'} for k in files)
    out.mkdir()
    def accept(name,raw):
        if hashlib.sha256(raw).hexdigest()!=files[name]:
            raise ValueError('Unexpected data digest for '+name)
        (out/name).write_bytes(raw)
    if source.is_dir():
        for name in files:
            accept(name,(source/name).read_bytes())
    else:
        with ZipFile(source) as z:
            for name in files:
                matches=[m for m in z.infolist() if Path(m.filename).name==name]
                if len(matches)!=1 or matches[0].file_size>100_000_000:
                    raise ValueError('No unique input for '+name)
                accept(name,z.read(matches[0]))
    return len(files)


def run(source):
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)
        pilot=out/'pilot'
        count=read_inputs(source,pilot)
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        def call(script,*args):
            subprocess.run([sys.executable,str(script),*args],env=env,check=True,cwd=out)
        call(INPUT.parent/'imaging.py',pilot,'--out',out/'imaging')
        got,ref=[pd.read_csv(d/'imaging.tsv',sep='\t') for d in (out/'imaging',INPUT)]
        pd.testing.assert_frame_equal(got,ref,check_exact=False,atol=1.e-10,rtol=1.e-10)
        before=json.loads((INPUT/'imaging.json').read_text())
        after=json.loads((out/'imaging/imaging.json').read_text())
        for key in before:
            if key not in {'checks','numpy','pandas','astropy','scipy','python'}:
                assert after[key]==before[key],key
        assert {k:r['rows'] for k,r in before['checks'].items()}=={k:r['rows'] for k,r in after['checks'].items()}
        post=pilot/'KPF_posterior.csv'
        draws,nrows=screen_kpf.draw(post)
        assert nrows==30_000 and draws.to_csv(index=False,sep='\t').encode()==(INPUT/'initial.tsv').read_bytes()
        call(ROOT/'prepare.py','--out',out/'states')
        call(ROOT/'replicate.py',post,'--out',out/'states')
        for name in ['states.txt','rep_ic.tsv','rep_states.txt']:
            assert (out/'states'/name).read_bytes()==(ROOT/'inputs'/name).read_bytes(),name
        rep=pd.read_csv(out/'states/rep_ic.tsv',sep='\t')
        cols=['star','mass','period','sma','ecc','w']
        unique=len(pd.concat([draws[cols],rep[cols]]).drop_duplicates())
        print('Verified',count,'input files,',len(got),'control and target fits, and 384 Cartesian states.')
        print('Distinct c orbits in the two samples together:',unique)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path,help='Archive or directory containing the pilot files')
    run(parser.parse_args().source)
