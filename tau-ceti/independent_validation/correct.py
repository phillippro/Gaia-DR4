"""Subtract one frozen bright-star correction from a TSV of raw signed AL visits.

A source ID is required for the appropriate whole-star omission fit. The
optional capped model is a sensitivity test. Neither model certifies coverage
outside the original training sample.
"""
from pathlib import Path
import argparse,csv,sys
from training.apply import apply_row,read_model

MODEL=Path(__file__).resolve().parent/'inputs/calibration.json'

def correct(row,model,method='median',mode='frozen'):
    sid=row.get('source_id')
    if not sid or not isinstance(sid,str) or not sid.isdecimal() or int(sid)<=0:
        raise ValueError('Keep the positive integer Gaia source_id as a decimal string')
    if mode not in ('capped','frozen') or method not in ('median','weighted'):
        raise ValueError('Unknown mode or combination')
    if any(k in row for k in ('correction_mode','add_to_al_uas','bias_uas','corrected_uas')):
        raise ValueError('Start from uncorrected AL visits')
    original=apply_row(row,model,method)
    g=float(row['G'])
    geff=max(2.81,min(3.81,g)) if mode=='capped' else g
    if geff!=g:
        use=apply_row(dict(row,G=geff),model,method)
        for k in ('bias_uas','add_to_al_uas','corrected_uas'):
            if k in use:original[k]=use[k]
    original.update(correction_mode=mode,G_in_linear_term=format(geff,'.12g'))
    return original

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('visits',type=Path)
    p.add_argument('--method',choices=['median','weighted'],default='median')
    p.add_argument('--mode',choices=['frozen','capped'],default='frozen')
    x=p.parse_args()
    model=read_model(MODEL)
    writer=None
    with x.visits.open(newline='') as f:
        for i,row in enumerate(csv.DictReader(f,delimiter='\t'),start=2):
            try:
                out=correct(row,model,x.method,x.mode)
            except (KeyError,TypeError,ValueError) as exc:
                p.error(f'row {i}: {exc}')
            if writer is None:
                writer=csv.DictWriter(sys.stdout,fieldnames=list(out),delimiter='\t',lineterminator='\n')
                writer.writeheader()
            writer.writerow(out)
    if writer is None:p.error('No input visits')
if __name__=='__main__':main()
