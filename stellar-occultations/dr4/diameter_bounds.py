"""Sensitivity bounds from cached SBDB absolute magnitudes for missing diameters.
python diameter_bounds.py first20_jpl.csv bounds.csv [--cache jpl_cache]
These are scenarios with assumed albedo, not measured sizes or 95% limits.
"""
import argparse
import csv
import json
import math
from pathlib import Path

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--cache',type=Path,default=Path('jpl_cache'))
    opts=ap.parse_args()
    H={}
    for f in sorted(opts.cache.glob('*.json')):
        payload=json.loads(f.read_text())['payload']
        for item in payload.get('phys_par',[]):
            if item['name']=='H' and item.get('value') is not None:
                H[payload['object']['des']]=float(item['value'])
    keys=['number_mp','transit_id','star','range_au','b_signed_mas']
    cols=keys+['H','albedo','D_scenario_km','R_scenario_mas','D_required_km']
    with opts.input.open() as src, opts.output.open('w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=cols)
        w.writeheader()
        for row in csv.DictReader(src):
            if math.isfinite(float(row.get('diameter_km') or 'nan')):
                continue
            if row['number_mp'] not in H or not row.get('b_signed_mas'):
                print('Missing input', row['number_mp'])
                continue
            mag=H[row['number_mp']]
            scale=(180/math.pi)*3.6e6/(2*float(row['range_au'])*149597870.7)
            for p in (0.03,0.14,0.50):
                d=1329*10**(-mag/5)/math.sqrt(p)
                w.writerow(dict(**{k:row[k] for k in keys},H=mag,albedo=p,
                                D_scenario_km=d,R_scenario_mas=d*scale,
                                D_required_km=abs(float(row['b_signed_mas']))/scale))


if __name__=='__main__':
    main()
