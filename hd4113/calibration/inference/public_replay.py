"""Create a self-contained local fit with the public HIP and public RV inputs.
No instrument team files or reference-chain posterior samples are bundled.
"""
import ast, hashlib, json, pathlib, shutil
import numpy as np
from setup_fit import fitted,ROOT,OUTPUT,FITS
import model

DEST=ROOT/'work'/'paper'/'public_fit'
CASE='public_esa'


def snippets(source,names):
    s=(ROOT/source).read_text()
    tree=ast.parse(s)
    objects={p.name:p for p in tree.body if isinstance(p,(ast.ClassDef,ast.FunctionDef))}
    return '\n\n'.join(ast.get_source_segment(s,objects[n]) for n in names)+'\n'


def build():
    d=FITS/CASE
    s=json.loads((d/'summary.json').read_text())
    assert (d/'complete').read_text().strip()==hashlib.sha256((d/'summary.json').read_bytes()).hexdigest()
    m=fitted(CASE)
    assert m.meta['matrix_sha256']==s['sampling']['matrix']
    assert m.meta['hip_source']=='ESA Java 2014' and m.meta['rv_source']==CASE
    assert m.meta['rv_keys']==['C98','C07','C14','Keck1','Keck2']
    assert sum(m.meta['n_rv'].values())==459 and m.meta['n_hip']==97 and m.meta['n_gaia']==679
    assert set(m.meta['input_sha256'])=={'CORALIE_DR1_archive.csv','public_DACE','HD4113_hip2.abs','hipcat.csv','epoch.xml'}
    assert s['sampling']['proposal']=='own pilots'
    DEST.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(DEST/'matrix.npz',rows=m.rows,cov=m.image_covariance,
                  reference=model.REFERENCE,colour_sigma=m.colour_sigma)
    for f in ['config.json','inputs.json','summary.json','proposal.npz','param_draws.npz','joint_draws.npz']:
        shutil.copyfile(d/f,DEST/f)
    for f in ['likelihood.cpp','rv_noise.hpp']:
        shutil.copyfile(ROOT/'posterior'/f,DEST/f)
    engine='''"""Portable copy of the numerical routines used for the public comparison.
Assembled from the HD 4113 analysis with inference/public_replay.py.
"""
import ctypes as ct
import time
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from scipy.special import gammaln,logsumexp,ndtri

DIR=Path(__file__).resolve().parent
DF=18.
LEVELS=[.025,.16,.5,.84,.975]
SOFT=np.array([1.,1.,1.,1.,1.,1.5,20.,30.])
'''
    for k in ['NAMES','GM','MASS_RATIO']:
        value=model.NAMES[:15] if k=='NAMES' else float(getattr(model,k))
        engine+=k+'='+repr(value)+'\n'
    engine+='REFERENCE=np.array('+repr(model.REFERENCE.tolist())+')\n\n'
    engine+=snippets('posterior/model.py',['Model'])
    engine+=snippets('posterior/diagnostics.py',['elements','rank','split','rhat'])
    engine+=snippets('posterior/report.py',['neff','summary','solve_transposed'])
    engine+=snippets('posterior/refine.py',['features','transform','Proposal','sample'])
    engine+=snippets('coralie/sampling.py',['values','reconstruct','trace'])
    ast.parse(engine)
    (DEST/'engine.py').write_text(engine)
    shutil.copyfile(ROOT/'inference'/'public_runner.py',DEST/'run.py')
    for f in ['inputs.json','summary.json','config.json']:
        x=(DEST/f).read_text()
        assert not any(t in x for t in ['PFS','MIKE','Users/','HD4113_KECK.vels','@gmail.']),f
    print('Prepared',DEST,m.rows.shape,flush=True)


def audit_files():
    work=ROOT/'work'
    data=DEST/'observations'
    data.mkdir(exist_ok=True)
    paths=[work/'epoch.xml',work/'hip2/H003391.d',work/'posterior/hipcat.csv',
        work/'posterior/gravity/controls_allsky.csv',work/'coralie/archive.csv',
        work/'inference/public_rv.json',work/'paper/sphere_astrometry.csv',work/'paper/image_covariance_mas2.csv']
    for f in paths:
        assert f.is_file() and not f.is_symlink()
        shutil.copyfile(f,data/f.name)
    code=(ROOT/'posterior/global_frame.py').read_text().split('\ndef main(', 1)[0]
    code=code.replace('import subprocess\n','').replace('BASE = Path(__file__).resolve().parents[1] / "work" / "posterior" / "gravity"\n','')
    ast.parse(code)
    (DEST/'frame_fit.py').write_text(code.rstrip()+'\n')
    shutil.copyfile(ROOT/'inference/public_audit.py',DEST/'audit.py')


if __name__=='__main__':
    import sys
    if '--audit-only' not in sys.argv:build()
    audit_files()
