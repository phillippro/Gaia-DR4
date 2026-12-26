"""Freeze the initial Hipparcos x DR3 list without using any DR4 residuals."""
import argparse
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
G0, C0 = 3.31, 1.045


def candidates(path):
    cols = ['dr3_source_id','Gmag_dr3','bp_rp_dr3','dr3_ra','dr3_dec','dr3_pmra','dr3_pmdec']
    d = pd.read_csv(path, sep='|', usecols=cols, dtype={'dr3_source_id':str})
    old = pd.read_csv(ROOT/'results/controls.tsv', sep='\t', dtype=str).source_id
    d = d[~d.dr3_source_id.isin(old)].drop_duplicates('dr3_source_id')
    d = d[(abs(d.Gmag_dr3-G0) <= .50) & (abs(d.bp_rp_dr3-C0) <= .50)].copy()
    d['tie'] = d.dr3_source_id.map(lambda x: sha256(('tau-g4-v1-'+x).encode()).hexdigest())
    # Randomize within strata of width 0.1 mag. Every third star goes to evaluation.
    d['bin'] = np.floor((d.Gmag_dr3-(G0-.5))/.1).astype(int)
    d = d.sort_values(['bin','tie'])
    d['split'] = np.where(d.groupby('bin').cumcount()%3==1, 'test','train')
    return d[cols+['split']].sort_values('dr3_source_id')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('hip_dr3', type=Path)
    parser.add_argument('--out',type=Path,default=ROOT/'candidates.tsv')
    args = parser.parse_args()
    d = candidates(args.hip_dr3)
    d.to_csv(args.out,sep='\t',index=False,mode='x')
    print(d.split.value_counts(),sha256(args.out.read_bytes()).hexdigest())
