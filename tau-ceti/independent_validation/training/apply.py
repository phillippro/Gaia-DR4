"""Apply the external additive correction to signed Gaia AL visit residuals.

Uses only the Python standard library. Input and output are TSV files.
A row needs G, color (BP-RP), fov, row, year_offset, ac_rate and zeta.
If present, the selected response (median or weighted) must be in microarcseconds.
"""
from pathlib import Path
import json, csv, sys, argparse, math

MODEL=Path(__file__).resolve().parent/'output'/'calibration.json'

def read_model(path=MODEL):
    return json.loads(Path(path).read_text())

def bias(row,model,method='median'):
    b=model.get('omissions',{}).get(row.get('source_id'),model['parameters'])[method]
    g=float(row['G'])
    c=float(row['color'])
    f=float(row['fov'])
    r=float(row['row'])
    years=float(row['year_offset'])
    ac=float(row['ac_rate'])
    z=float(row['zeta'])
    if f not in (1,2) or r not in range(1,8):
        raise ValueError('Expected field 1 or 2 and CCD row 1 through 7')
    if not all(math.isfinite(x) for x in [g,c,years,ac,z]):
        raise ValueError('A required visit field is missing or nonfinite')
    return (b['intercept']+b['G']*(g-3.31)+b['color']*(c-1.045)
           +b['fov']*(2*f-3)+b['row_offsets'][int(r)-1]
           +b['year_offset']*years+b['ac_rate']*ac+b['zeta']*z)

def apply_row(row,model,method='median'):
    if 'bias_uas' in row or 'corrected_uas' in row:
        raise ValueError('Input appears to have already been corrected')
    if row.get('source_id') in model['training_source_ids'] and row.get('source_id') not in model.get('omissions',{}):
        raise ValueError('Training star. Use the whole-star omission fit from the analysis instead')
    d=bias(row,model,method)
    warnings=[k for k,(low,high) in model['training_ranges'].items() if not low<=float(row[k])<=high]
    out={**row,'reduction':method,'calibration_stars':57 if row.get('source_id') in model['training_source_ids'] else 58,'bias_uas':format(d,'.12f'),'add_to_al_uas':format(-d,'.12f'),
         'outside_training_ranges':','.join(warnings)}
    if method in row:
        a=float(row[method])
        if not math.isfinite(a):
            raise ValueError('AL response must be finite')
        out['corrected_uas']=format(a-d,'.12f')
    return out

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('table',type=Path)
    a.add_argument('--method',choices=['median','weighted'],default='median')
    a.add_argument('--model',type=Path,default=MODEL)
    opts=a.parse_args()
    model=read_model(opts.model)
    writer=None
    with opts.table.open(newline='') as stream:
        for row in csv.DictReader(stream,delimiter='\t'):
            value=apply_row(row,model,opts.method)
            if writer is None:
                writer=csv.DictWriter(sys.stdout,fieldnames=list(value),delimiter='\t',lineterminator='\n')
                writer.writeheader()
            writer.writerow(value)
    if writer is None:
        a.error('No visits in input file')

if __name__=='__main__':
    main()

