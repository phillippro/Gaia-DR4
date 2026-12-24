"""Recompute the observational results and the seeded experiments offline."""
import argparse
import json
import platform
from pathlib import Path
import numpy as np
import pandas as pd
from data import inputs, PERIODS, Epochs
from fetch import ROOT, cache, digest
from observations import Templates, cv, record, sensitivities, controls, transfer, BOOT
from recovery import simulate, SEED, DRAWS, NULLS, MATCH, GRID, AMPS


def run(folder, out):
    hashes = cache(folder)
    out.mkdir(parents=True, exist_ok=True)
    s, cov, im = inputs(folder)
    meta = record(s, cov, im, out)
    if tuple(meta[k] for k in ('raw','retained','groups','ccd','paired')) != (79,59,30,522,521):
        raise ValueError("Pilot selection changed")
    meta['pilot_ccd_fit'] = Epochs(folder/'astro.csv', pilot=True).reduce()[0].tolist()
    print('Sample and CCD fits', meta, flush=True)
    sensitivities(s,folder,out)
    cv(s,cov,Templates(s,folder,out),out)
    controls(folder,s,out)
    transfer(s,out)
    simulate(s,out)
    source = sorted(ROOT.glob('*.py')) + [ROOT/'inputs.json', ROOT.parent/'Tau_Ceti_DR4_pilot/check.py']
    meta.update(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                source_sha256={p.name:digest(p.read_bytes()) for p in source},
                input_sha256=hashes, seed=SEED, paired_bootstrap=BOOT,
                period_count=len(GRID), periods_d=PERIODS, amplitude_uas=AMPS, match_fraction=MATCH,
                null_draws=NULLS, validation_nulls=NULLS//2, draws_per_cell=DRAWS,
                grid_bounds_d=[float(GRID.min()), float(GRID.max())],
                evidence='Observed Gaia epochs and conditional group-sign simulations')
    (out/'summary.json').write_text(json.dumps(meta,indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=ROOT/'work')
    parser.add_argument('--out', type=Path, default=ROOT/'results')
    args = parser.parse_args()
    run(args.data,args.out)
