"""Describe frozen candidate scores without modifying detection, peak or follow-up decisions.
Example: python -B hybrid/grade.py --input hybrid/observed.csv --out hybrid/graded.csv
"""
from pathlib import Path
import pandas as pd
import numpy as np
import argparse
H=Path(__file__).resolve().parent
def annotate(t):
    x=t.copy()
    score=x[['r_raw','r_clean','r_oo']].max(axis=1)
    if not score.between(0.,1.).all():
        raise ValueError('No valid period reliability score for one or more rows')
    x['peak_score']=score
    x['peak_grade']=np.where(x.hy_deploy,np.array(['D','C','B','A'])[np.searchsorted([.5,.8,.95],score,side='right')],'unselected')
    x['peak_origin']=np.array(['raw','detrended','openorbit'])[x.hy_peak.to_numpy(int)]
    return x
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=H/'observed.csv')
    p.add_argument('--out',type=Path,default=H/'graded.csv')
    args=p.parse_args()
    if args.input.resolve()==args.out.resolve():p.error('Use a new output file')
    x=annotate(pd.read_csv(args.input,dtype={'source_id':'int64','region':str},float_precision='round_trip'))
    x.to_csv(args.out,index=False)
    print(pd.crosstab(x.review,x.peak_grade))
if __name__=='__main__':main()
