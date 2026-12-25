"""Rebuild the exact 96 matched inner configurations from the saved KPF table."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import os
import tempfile

import pandas as pd
import numpy as np
import rebound as rb

ROOT = Path(__file__).resolve().parent
INPUT = ROOT.parent / 'recheck' / 'results'
BATCH = ROOT.parent / 'hat-p-7-cascade' / 'batch'
sys.path.insert(0, str(ROOT.parent / 'recheck'))
from compare import check_ic


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=ROOT/'work/recreated')
    args=p.parse_args()
    run = json.loads((INPUT / 'run.json').read_text())
    raw = (INPUT / 'initial.tsv').read_bytes().replace(b'\t', b',')
    assert digest(raw) == run['ic_sha256']
    assert digest((BATCH/'screen.py').read_bytes()) == run['screen_sha256']
    assert rb.__version__ == run['rebound'] == '4.6.0'
    sys.path.insert(0, str(BATCH))
    home = Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / 'ic.csv').write_bytes(raw)
        os.chdir(tmp)
        try:
            import screen
        finally:
            os.chdir(home)
    assert Path(screen.__file__).resolve() == BATCH / 'screen.py'
    check_ic(screen.D)
    out = args.out
    out.mkdir(parents=True,exist_ok=True)
    if any((out/k).exists() for k in ('states.txt','initial.json')):
        raise FileExistsError('Use an unused destination to protect saved states.')
    table = []
    max_delta = 0
    for i,d in screen.D.iterrows():
        sims = [screen.start(d, b) for b in (0,1)]
        for b, s in enumerate(sims):
            assert s.N == 3+b
            x = [i*2+b, int(d.id), int(d.phase), b, int(d.source), float(d.qc),
                 s.G, s.particles[1].n, s.N]
            for p in s.particles:
                x += [p.m, p.r, *p.xyz, *p.vxyz]
            table.append(' '.join(map(str,x)))
            assert abs(s.orbits()[0].a-3) < 1e-10
            assert abs(s.orbits()[1].a*(1-s.orbits()[1].e)-d.qc) < 1e-10
            assert np.isfinite(x).all()
        def relative(s):
            return np.array([[*(p-s.particles[0]).xyz,*(p-s.particles[0]).vxyz] for p in s.particles[1:3]])
        max_delta = max(max_delta, np.abs(relative(sims[0])-relative(sims[1])).max())
    assert max_delta < 1e-12
    data = ('\n'.join(table)+'\n').encode()
    (out/'states.txt').write_bytes(data)
    run.update(max_initial_relative_coordinate_difference=float(max_delta), states_sha256=digest(data),
               pandas=pd.__version__, numpy=np.__version__, rebound=rb.__version__)
    (out/'initial.json').write_text(json.dumps(run,indent=2)+'\n')
    print('Prepared',len(table),'states in au, years, solar masses',run['states_sha256'])


if __name__ == '__main__':
    main()
