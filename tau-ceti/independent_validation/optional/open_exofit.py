"""Open the exact user-supplied ExoFit archive locally. No archive is redistributed."""
import hashlib
import os
from pathlib import Path
import sys
from zipfile import ZipFile

BASE=Path(__file__).resolve().parent
EXO_SHA='854e662db9980a24866b088b4d46e1d8f49315ea444a0591ee418af5cba57fc7'
ARCHIVE=Path(os.environ.get('EXOFIT_ZIP',str(Path.home()/'Desktop'/'ExoFit.zip'))).expanduser()
TMP=BASE/'tmp'
PKG=TMP/('exofit_'+EXO_SHA[:12]+'_'+str(sys.version_info.major)+str(sys.version_info.minor))
os.environ.setdefault('MPLBACKEND','Agg')
os.environ.setdefault('MPLCONFIGDIR',str(TMP/'mpl'))
os.environ.setdefault('NUMBA_CACHE_DIR',str(TMP/'numba'))
os.environ.setdefault('NUMBA_DISABLE_JIT','1')

def digest(b):
    return hashlib.sha256(b).hexdigest()


def prepare():
    if digest(ARCHIVE.read_bytes())!=EXO_SHA:
        raise ValueError('Set EXOFIT_ZIP to the desktop ExoFit.zip used for this analysis. See README.md for its SHA-256.')
    with ZipFile(ARCHIVE) as z:
        for name in z.namelist():
            if not name.startswith('ExoFit/exofit/') or name.endswith('/') or '__pycache__' in name:
                continue
            rel=Path(name).relative_to('ExoFit')
            assert not rel.is_absolute() and '..' not in rel.parts
            if rel.name.startswith('.') or rel.suffix in ('.pyc','.pyo'):
                continue
            raw=z.read(name)
            # Python 3.9 does not support evaluated PEP 604 types or
            # keyword-only dataclasses. Apply a syntax-only compatibility
            # change in scratch notebook modules. The fitting code is original.
            if sys.version_info<(3,10) and rel.parent==Path('exofit/notebook') and rel.suffix=='.py':
                s=raw.decode('utf-8')
                if rel.name=='sky_plotting.py':
                    assert s.count('@dataclass(frozen=True, kw_only=True)')==2
                    s=s.replace('@dataclass(frozen=True, kw_only=True)','@dataclass(frozen=True)')
                    s=s.replace("gaia_model_epochs: str = 'all'","gaia_model_epochs: str")
                raw=('from __future__ import annotations\n'+s).encode()
            out=PKG/rel
            out.parent.mkdir(exist_ok=True,parents=True)
            if not out.exists() or out.read_bytes()!=raw:
                out.write_bytes(raw)
        for module in ['astrometry','photocenter','orbit','joint','data']:
            file='exofit/'+module+'.py'
            assert z.read('ExoFit/'+file)==(PKG/file).read_bytes()
    sys.path.insert(0,str(PKG))
    import exofit
    assert Path(exofit.__file__).resolve().parent==(PKG/'exofit').resolve()
    return exofit

exofit=prepare()

if __name__=='__main__':
    from exofit.notebook.astrometry_figure_data import astrometry_figure_data,scan_series_data
    from exofit.notebook.sky_plotting import SkyPlots
    from exofit.notebook.defaults import workflow_defaults
    from exofit.notebook.plotting import FigureStyle
    print('Validated source archive',EXO_SHA)
    print(SkyPlots.from_config(workflow_defaults()))
    print(FigureStyle())
