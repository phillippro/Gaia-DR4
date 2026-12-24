"""Compare calibrated Gaia point estimates with local binned RV series."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from bright_archive import OUT
from data import Epochs, YEAR, orbit, solve
from fetch import ROOT
from observations import save
from rv_check import SETS, fit, series


def comparison(rv_path, results=OUT):
    d, meta = series(rv_path)
    s = Epochs(ROOT/'work/astro.csv')
    b,_,_,ys = s.reduce()
    records = []
    for row in pd.read_csv(results/'target.tsv',sep='\t').itertuples():
        p = row.period_d
        if p == 0:
            continue
        x = np.c_[s.h,orbit(s.time,s.h,p)]
        coeff = solve(x,ys[row.method]-row.offset/1000)
        major,minor = np.linalg.svd(coeff[-4:].reshape(2,2),compute_uv=False)
        plx = b[4]+coeff[4]
        if not np.allclose([1000*major,plx], [row.amp_uas,row.plx],rtol=1.e-7):
            raise ValueError('Calibrated sky fit differs from the supplied results')
        pred = 2*np.pi*4740.47046*YEAR/p * np.sqrt(major**2-minor**2)/plx
        for omit in ('none',)+SETS:
            sub = d[d.instrument!=omit]
            records.append(dict(method=row.method,period_d=p,omit=omit,rows=len(sub),
                                implied_K_m_s=pred, **{f'K_floor{j}':fit(sub,p,j) for j in [0,1,2]}))
    out = ROOT/'work/rv'
    out.mkdir(parents=True,exist_ok=True)
    save(out,'calibrated',records)
    save(out,'calibrated_inputs',meta)
    print(pd.DataFrame(records).query("omit=='none'").to_string(index=False))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('rv_directory',type=Path)
    comparison(parser.parse_args().rv_directory)
